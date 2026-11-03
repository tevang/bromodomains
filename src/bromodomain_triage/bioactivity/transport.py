"""Shared online transport discipline for the bioactivity clients.

One thin HTTPS helper used by every source client (design decision 1 —
the ONLY shapes of network failure handling this capability has), cut
from the same cloth as ``structures.rcsb._request``:

- retries with jittered backoff on transport failures and HTTP
  404/429/5xx (honouring ``Retry-After`` when the source sends it);
- HTTP 404 is retried with a dedicated budget of longer, escalating
  backoff — for the list/filter endpoints these clients call a 404 is
  EMPIRICALLY spurious under source load (observed 2026-10-31: ChEMBL
  ``target.json?target_components__accession=O60885`` answered 404 in
  sustained bursts across two runs an hour apart while answering 200
  before and after), so it is retried separately from the ordinary
  budget. When the budget is exhausted the fault BODY decides (review
  round 1, F5): only PubChem's in-band ``PUGREST.NotFound`` fault is a
  deterministic "no match" (:class:`SourceNotFoundError`); every other
  terminal 404 body surfaces as :class:`SourceError` — a sustained
  spurious burst can never masquerade as "no assays" (the
  F8/``NoMatchError`` discipline);
- an explicitly-empty body is a transport-level ERROR for these GET
  endpoints (the sources never answer 200-with-no-body legitimately),
  so the empty-vs-error distinction is never silent.

The politeness policy (small concurrency, per-source pacing) lives in
the miner; this module only guarantees the retry/sleep contract below.
"""

from __future__ import annotations

import json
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


def _read_error_body(exc: urllib.error.HTTPError) -> bytes | None:
    """Best-effort body of an HTTP error response (``None`` unreadable)."""
    try:
        return exc.read()
    except Exception:  # noqa: BLE001 - error-path forensics, never fatal
        return None


def is_authoritative_not_found(body: bytes | None) -> bool:
    """True iff ``body`` is PubChem's structured ``PUGREST.NotFound`` fault.

    The in-band "no match" signal is source-specific (review round 1, F5):
    ChEMBL signals no-match as ``200 + an empty collection`` and BindingDB
    as ``affinities: []``, so for those clients a status-404 NEVER maps to
    a legitimate no-match. Only PubChem answers the unmapped case with a
    404 carrying ``{"Fault": {"Code": "PUGREST.NotFound", ...}}`` — that
    body, and nothing else, authoritatively means "no mapping"; a bare or
    foreign 404 body (proxy pages, load-shed bursts) is a FAILURE.
    """
    if not body:
        return False
    try:
        document = json.loads(body)
    except (json.JSONDecodeError, UnicodeDecodeError):
        return False
    fault = document.get("Fault") if isinstance(document, dict) else None
    if not isinstance(fault, dict):
        return False
    return fault.get("Code") == "PUGREST.NotFound"


def get_bytes(url: str, *, user_agent: str = USER_AGENT) -> bytes:
    """GET ``url`` with retries + backoff (429/5xx/transients).

    HTTP 404 is retried on its own escalating budget (a bare 404 is not
    authoritative — EBI intermittently answers spurious 404s under
    load, observed live 2026-10-31 for accessions that resolve 200 on
    retry); when that budget is exhausted the response BODY decides
    (review round 1, F5): PubChem's structured ``PUGREST.NotFound``
    fault raises :class:`SourceNotFoundError` (the legitimate
    no-mapping case), while any other terminal 404 body (bare, proxy
    page, HTML error — a spurious burst outlasting the retries) raises
    :class:`SourceError` as a counted FAILURE, never an unmapped
    target. The legitimate no-match cases of the other clients are
    in-band (ChEMBL ``200 + targets: []``, BindingDB ``affinities:
    []``), so their 404s always take the failure path. Other non-2xx
    statuses raise :class:`SourceError` after the retry budget is
    exhausted. A syntactically-successful response with an EMPTY body
    is retried as a transient and then raises loudly (never a silent
    empty result): sources signal "no data" in-band (ChEMBL
    ``activities: []``, PubChem ``PUGREST.NotFound`` 404, BindingDB
    ``affinities: []``), so a persistent empty-body 200 can only be
    truncation or a proxy hiccup — while an intermittent one (observed
    live 2026-11-01 from BindingDB under load) resolves on retry.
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
                # backoff before surfacing. Only an AUTHORITATIVE
                # no-match body (PubChem's PUGREST.NotFound fault) may
                # surface as SourceNotFoundError; any other terminal 404
                # body (bare, proxy page, HTML error) is a sustained
                # failure and raises SourceError — a spurious-404 burst
                # outlasting the budget must never be silently
                # classified as "no assays" (review round 1, F5).
                last = exc
                last_body = _read_error_body(exc)
                not_found_attempts += 1
                if not_found_attempts <= _NOT_FOUND_ATTEMPTS:
                    time.sleep(10.0 * not_found_attempts + random.uniform(0, 1))
                    continue
                if is_authoritative_not_found(last_body):
                    raise SourceNotFoundError(
                        f"no match at {url} (HTTP 404 PUGREST.NotFound,"
                        f" retried {_NOT_FOUND_ATTEMPTS}x)"
                    ) from exc
                snippet = (
                    last_body[:120].decode("utf-8", "replace")
                    if last_body
                    else "<no body>"
                )
                raise SourceError(
                    f"sustained HTTP 404 burst at {url} without an"
                    " authoritative no-match body (PUGREST.NotFound) —"
                    f" counted as a FAILURE, never unmapped (retried"
                    f" {_NOT_FOUND_ATTEMPTS}x; last body: {snippet})"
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
