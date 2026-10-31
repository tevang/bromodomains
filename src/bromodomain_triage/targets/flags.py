"""Ledger-row carriers for curation flags (design decision 4).

The evidence-ledger schema rejects unknown fields, so curation flags ride
canonical-compatible carriers: a token in the ledger row's ``infra_note``
field and explicit text in ``confidence_reason``. The spec additionally
requires a flagged record's confidence to be *set accordingly* at write
time, so when any flag fires :func:`row_flags` also emits a
``confidence_value`` capped at :data:`FLAG_CONFIDENCE_CAP` — a flagged row
can never silently keep a high confidence value (review round 1, finding
F6). Writers merge the dict returned by :func:`row_flags` into their row —
they never invent their own encoding::

    row = {**row, **row_flags(span_check, attribution_verdict)}

Flag carriers are duck-typed (the :class:`FlagCarrier` protocol): any
object with a ``flag`` token (``str | None``) and a ``confidence_text``
explanation. :func:`row_flags` returns an empty dict for unflagged input
so merging is a no-op on clean records.
"""

from __future__ import annotations

from typing import Protocol, runtime_checkable

#: Canonical write-time confidence cap for flagged rows. The spec
#: ("Multi-domain attribution is flagged … set its confidence
#: accordingly") does not fix a numeric value; 0.5 is the canonical
#: mid-scale cap this change writes whenever a curation flag fires.
FLAG_CONFIDENCE_CAP = 0.5


@runtime_checkable
class FlagCarrier(Protocol):
    """A curation result that may carry a canonical-ledger flag."""

    #: The ``infra_note`` token (``None`` when nothing is flagged).
    flag: str | None
    #: Human-readable confidence guidance for the ledger
    #: ``confidence_reason`` when the flag fires.
    confidence_text: str


def row_flags(
    *carriers: FlagCarrier,
    base_confidence_reason: str | None = None,
    current_confidence_value: float | None = None,
) -> dict[str, object]:
    """Return canonical ledger field values for the given curation results.

    Returns a dict with ``infra_note`` (space-separated flag tokens),
    ``confidence_reason`` (the carriers' confidence guidance, with the
    writer's own ``base_confidence_reason`` appended when given) and — when
    any carrier is flagged — ``confidence_value`` capped at
    :data:`FLAG_CONFIDENCE_CAP` (lowered further only when the writer's
    ``current_confidence_value`` is already below the cap), so merging the
    dict into a row always *sets the confidence accordingly* (spec). All
    values validate against the ledger's canonical vocabulary. An empty
    dict is returned when no carrier is flagged.
    """
    tokens: list[str] = []
    texts: list[str] = []
    for carrier in carriers:
        if carrier.flag is None:
            continue
        if carrier.flag not in tokens:
            tokens.append(carrier.flag)
        if carrier.confidence_text and carrier.confidence_text not in texts:
            texts.append(carrier.confidence_text)
    out: dict[str, object] = {}
    if tokens:
        out["infra_note"] = " ".join(tokens)
        confidence = FLAG_CONFIDENCE_CAP
        if current_confidence_value is not None:
            confidence = min(current_confidence_value, confidence)
        out["confidence_value"] = confidence
    if texts:
        parts = texts + ([base_confidence_reason] if base_confidence_reason else [])
        out["confidence_reason"] = "; ".join(parts)
    return out
