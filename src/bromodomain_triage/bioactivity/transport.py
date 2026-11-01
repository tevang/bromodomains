"""Shared online transport discipline for the bioactivity clients.

One thin HTTPS helper used by every source client (design decision 1 —
the ONLY shapes of network failure handling this capability has), cut
from the same cloth as ``structures.rcsb._request``:

- retries with jittered backoff on transport failures and HTTP
  404/429/5xx (honouring ``Retry-After`` when the source sends it);
- HTTP 404 raises :class:`SourceNotFoundError` after a dedicated retry
  budget with longer, escalating backoff — for the list/filter
  endpoints these clients call a 404 is EMPIRICALLY spurious under
  source load (observed 2026-10-31: ChEMBL
  ``target.json?target_components__accession=O60885`` answered 404 in
  sustained bursts across two runs an hour apart while answering 200
  before and after), so it is retried separately from the ordinary
  budget and only then surfaces as a deterministic "no match" (the
  F8/``NoMatchError`` discipline);
- an explicitly-empty body is a transport-level ERROR for these GET
  endpoints (the sources never answer 200-with-no-body legitimately),
  so the empty-vs-error distinction is never silent.

The politeness policy (small concurrency, per-source pacing) lives in
the miner; this module only guarantees the retry/sleep contract below.
"""

from __future__ import annotations

import random
import time
import urllib.error
import urllib.request

from .errors import SourceError, SourceNotFoundError

#: Shared User-Agent: identifies the miner politely to all sources.
USER_AGENT = "bromodomain-triage-bioactivity-mining/0.1"

_TIMEOUT_S = 120
_RETRIES = 4
#: Extra attempts with a longer, escalating backoff for HTTP 404: EBI
#: intermittently answers spurious 404s in sustained bursts (observed
#: live 2026-10-31 across two runs an hour apart — bursts outlasted the
#: ordinary retry window). The legitimate no-match cases are in-band
#: (ChEMBL ``200 + targets: []``, PubChem ``PUGREST.NotFound`` body), so
#: spending up to ~1 minute on a genuine 404 misclassifies nothing.
_NOT_FOUND_ATTEMPTS = 3


def _retry_after_seconds(exc: urllib.error.HTTPError) -> float | None:
    value = exc.headers.get("Retry-After") if exc.headers else None
    if value is None:
        return None
    try:
        return max(0.0, float(value))
    except ValueError:
        return None


def get_bytes(url: str, *, user_agent: str = USER_AGENT) -> bytes:
    """GET ``url`` with retries + backoff (429/5xx/transients).

    HTTP 404 raises :class:`SourceNotFoundError` after a short retry
    budget (never disguised — the F8/``NoMatchError`` discipline): for
    the list/filter endpoints these clients call, a bare 404 is not
    authoritative — EBI intermittently answers spurious 404s under load
    (observed live 2026-10-31 for accessions that resolve 200 on
    retry), while the legitimate no-match case is 200-with-an-empty-
    collection (ChEMBL) or an in-band ``PUGREST.NotFound`` (PubChem).
    Retrying pays up to ~30 s on genuine 404s and never misclassifies
    a transient. Other non-2xx statuses raise :class:`SourceError`
    after the retry budget is exhausted. A syntactically-successful
    response with an EMPTY body is retried as a transient and then
    raises loudly (never a silent empty result): sources signal "no
    data" in-band (ChEMBL ``activities: []``, PubChem
    ``PUGREST.NotFound`` 404, BindingDB ``affinities: []``), so a
    persistent empty-body 200 can only be truncation or a proxy hiccup
    — while an intermittent one (observed live 2026-11-01 from
    BindingDB under load) resolves on retry.
    """
    last: Exception | None = None
    attempts = 0
    not_found_attempts = 0
    while True:
        try:
            request = urllib.request.Request(
                url, headers={"User-Agent": user_agent}
            )
            with urllib.request.urlopen(request, timeout=_TIMEOUT_S) as response:
                body = response.read()
                status = response.status
            if body:
                return body
            # An empty-body 200 (observed live 2026-11-01: BindingDB
            # intermittently 200s with an empty body under load while the
            # same URL serves data on retry) is a transient-class failure:
            # retry within the ordinary budget, then raise loudly.
            last = SourceError(f"empty response body from {url} (HTTP {status})")
            attempts += 1
            if attempts >= _RETRIES:
                break
            time.sleep((1.5 * attempts) + random.uniform(0, 0.75))
            continue
        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                # A sustained spurious-404 burst (observed live
                # 2026-10-31) outlasts the ordinary retry window — 404s
                # get their own budget with a longer, escalating
                # backoff before surfacing as SourceNotFoundError.
                last = exc
                not_found_attempts += 1
                if not_found_attempts <= _NOT_FOUND_ATTEMPTS:
                    time.sleep(10.0 * not_found_attempts + random.uniform(0, 1))
                    continue
                raise SourceNotFoundError(
                    f"no match at {url} (HTTP 404, retried"
                    f" {_NOT_FOUND_ATTEMPTS}x)"
                ) from exc
            last = exc
            retry_after = _retry_after_seconds(exc)
            if exc.code in (429, 500, 502, 503, 504):
                time.sleep(
                    retry_after
                    if retry_after is not None
                    else (1.5 * (attempts + 1)) + random.uniform(0, 0.75)
                )
                attempts += 1
                if attempts >= _RETRIES:
                    break
                continue
            # A non-retryable status (e.g. 400 from a malformed request,
            # 403 from a policy block) must not be retried: raise loudly.
            raise SourceError(f"failed to fetch {url}: HTTP {exc.code}") from exc
        except (urllib.error.URLError, TimeoutError) as exc:
            last = exc
        attempts += 1
        if attempts >= _RETRIES:
            break
        time.sleep((1.5 * attempts) + random.uniform(0, 0.75))
    raise SourceError(f"failed to fetch {url}: {last}") from last
