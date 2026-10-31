"""Ledger-row carriers for curation flags (design decision 4).

The evidence-ledger schema rejects unknown fields, so curation flags ride
canonical-compatible carriers: a token in the ledger row's ``infra_note``
field and explicit text in ``confidence_reason``. Writers merge the dict
returned by :func:`row_flags` into their row — they never invent their own
encoding::

    row = {**row, **row_flags(span_check, attribution_verdict)}

Flag carriers are duck-typed (the :class:`FlagCarrier` protocol): any
object with a ``flag`` token (``str | None``) and a ``confidence_text``
explanation. :func:`row_flags` returns an empty dict for unflagged input
so merging is a no-op on clean records.
"""

from __future__ import annotations

from typing import Protocol, runtime_checkable


@runtime_checkable
class FlagCarrier(Protocol):
    """A curation result that may carry a canonical-ledger flag."""

    #: The ``infra_note`` token (``None`` when nothing is flagged).
    flag: str | None
    #: Human-readable confidence guidance for the ledger
    #: ``confidence_reason`` when the flag fires.
    confidence_text: str


def row_flags(
    *carriers: FlagCarrier, base_confidence_reason: str | None = None
) -> dict[str, str]:
    """Return canonical ledger field values for the given curation results.

    Returns a dict with ``infra_note`` (space-separated flag tokens) and/or
    ``confidence_reason`` (the carriers' confidence guidance, with the
    writer's own ``base_confidence_reason`` appended when given), suitable
    for ``{**row, **row_flags(...)}``; both values validate against the
    ledger's canonical vocabulary. An empty dict is returned when no
    carrier is flagged.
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
    out: dict[str, str] = {}
    if tokens:
        out["infra_note"] = " ".join(tokens)
    if texts:
        parts = texts + ([base_confidence_reason] if base_confidence_reason else [])
        out["confidence_reason"] = "; ".join(parts)
    return out
