"""Exact-key conflict detection and history-preserving curator arbitration."""
from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace

from bromodomain_triage.ledger import Ledger
from bromodomain_triage.ledger.errors import LedgerError

from .errors import ConflictError, ContractError
from .models import (
    POLICY_DEFAULT,
    POLICY_MANUAL_ONLY,
    ConflictRecord,
    Correction,
    CuratorDecision,
    ExactExperimentalKey,
    canonical_json,
    content_key,
    fingerprint,
)

_ROW_METADATA = {
    "id", "superseded_by", "created_at", "agent", "run_id", "config_hash", "code_version",
}


def exact_key(row: Mapping[str, object], *, context_fingerprint: str | None = None) -> ExactExperimentalKey:
    return ExactExperimentalKey.from_row(row, context_fingerprint=context_fingerprint)


def detect_conflicts(
    rows: Sequence[Mapping[str, object]],
    *,
    policy_version: str = POLICY_DEFAULT,
) -> tuple[ConflictRecord, ...]:
    """Report only independent contradictory outcomes inside one exact key."""
    if policy_version not in {POLICY_DEFAULT, POLICY_MANUAL_ONLY}:
        raise ConflictError(f"unknown conflict policy {policy_version!r}")
    groups: dict[str, list[Mapping[str, object]]] = {}
    keys: dict[str, ExactExperimentalKey] = {}
    for row in rows:
        if row.get("superseded_by") is not None or row.get("evidence_type") != "direct_measurement":
            continue
        key = exact_key(row)
        # Canonical serialization includes sequence and experimental context,
        # neither source hierarchy nor recency affects grouping.
        identity = canonical_json(key.to_dict())
        groups.setdefault(identity, []).append(row)
        keys[identity] = key
    conflicts = []
    for identity, participants in sorted(groups.items()):
        if len(participants) < 2 or len({row.get("outcome") for row in participants}) < 2:
            continue
        if len({(row.get("provenance_kind"), row.get("provenance_ref")) for row in participants}) < 2:
            continue  # same observation: an explicit Correction, not source arbitration
        ordered = sorted(participants, key=lambda row: (str(row["provenance_kind"]), str(row["provenance_ref"]), str(row["id"])))
        key = keys[identity]
        status = "manual_review_required" if key.context_fingerprint is not None else "ambiguous_context"
        conflicts.append(ConflictRecord(
            conflict_id="conflict-" + fingerprint({
                "policy": policy_version, "exact_key": identity,
                "participants": sorted(str(row["id"]) for row in ordered),
            })[:24],
            exact_key=key, participant_row_ids=tuple(str(row["id"]) for row in ordered),
            participant_content_keys=tuple(content_key(row) for row in ordered),
            status=status,
            unresolved_reason=(
                "independent contradictory outcomes; no source or recency hierarchy"
                if status == "manual_review_required" else
                "exact experimental context is missing or ambiguous"
            ),
        ))
    return tuple(conflicts)


def _history(ledger: Ledger) -> dict[str, Mapping[str, object]]:
    return {str(row["id"]): row for row in ledger.query(include_superseded=True)}


def _contextual_key(
    row: Mapping[str, object], declared_context: str | None,
) -> ExactExperimentalKey:
    """Bind a curator-declared context without overriding recorded context."""
    recorded = exact_key(row).context_fingerprint
    if declared_context is not None and recorded not in {None, declared_context}:
        raise ConflictError("curator context contradicts the row's recorded experimental context")
    return exact_key(row, context_fingerprint=declared_context or recorded)


def _checked_participants(
    ledger: Ledger,
    participant_ids: Sequence[str],
    participant_keys: Sequence[Mapping[str, str]],
    *,
    context_fingerprint: str | None = None,
) -> tuple[dict[str, Mapping[str, object]], ExactExperimentalKey]:
    history = _history(ledger)
    if not participant_ids or len(participant_ids) != len(participant_keys):
        raise ConflictError("decision participants and stable content keys are incomplete")
    rows = []
    for row_id, expected in zip(participant_ids, participant_keys):
        row = history.get(row_id)
        if row is None:
            raise ConflictError(f"exact-key participant {row_id!r} is absent")
        if content_key(row) != dict(expected):
            raise ConflictError(f"participant {row_id!r} stable predecessor content has changed")
        rows.append(row)
    try:
        # Recorded contexts must already be one exact key. A declaration may
        # supply missing context, never overwrite a contradictory observation.
        raw_keys = [exact_key(row) for row in rows]
        recorded_contexts = {key.context_fingerprint for key in raw_keys if key.context_fingerprint is not None}
        if len(recorded_contexts) > 1:
            raise ConflictError("cross-key/cross-context arbitration is refused")
        # Missing context remains unresolved during detection. A curator's
        # explicit declaration may bind it to the one recorded compatible
        # context, but every non-context exact-key field must already agree.
        without_context = [replace(key, context_fingerprint=None) for key in raw_keys]
        if len({canonical_json(key.to_dict()) for key in without_context}) != 1:
            raise ConflictError("cross-key/cross-assay/inference arbitration is refused")
        keys = [_contextual_key(row, context_fingerprint) for row in rows]
        canonical = [canonical_json(key.to_dict()) for key in keys]
        if len(set(canonical)) != 1:
            raise ConflictError("cross-key/cross-assay/inference arbitration is refused")
        keys[0].require_arbitrable()
    except ContractError as exc:
        raise ConflictError(str(exc)) from exc
    return history, keys[0]


def _decision_row(
    winner: Mapping[str, object],
    *,
    decision_id: str,
    decision_run_id: str,
    curator_identity: str,
    rationale: str,
    policy_version: str,
    replacement: Mapping[str, object] | None = None,
    operation: str = "curator_decision",
    experimental_context_fingerprint: str | None = None,
) -> dict[str, object]:
    for protected in ("id", "superseded_by", "created_at"):
        if replacement is not None and protected in replacement:
            raise ConflictError(f"replacement must not supply ledger-owned {protected}")
    if replacement is not None and any(
        replacement.get(field, winner.get(field)) != winner.get(field)
        for field in ("provenance_kind", "provenance_ref")
    ):
        raise ConflictError("a correction must retain the exact observation's provenance identity")
    row = dict(replacement) if replacement is not None else {
        key: value for key, value in winner.items() if key not in _ROW_METADATA
    }
    for field, actual in (("run_id", row.get("run_id")), ("agent", row.get("agent"))):
        if actual is not None:
            raise ConflictError(f"replacement {field} is assigned only by the arbitration coordinator")
    prior_reason = str(winner.get("confidence_reason") or "")
    row["confidence_reason"] = (
        f"{prior_reason}; {operation} {decision_id}: {rationale}"
    ).strip("; ")
    recorded_context = exact_key(winner).context_fingerprint
    context_token = (
        f"experimental_context={experimental_context_fingerprint}"
        if experimental_context_fingerprint is not None and recorded_context is None else None
    )
    row["infra_note"] = " ".join(filter(None, (
        str(winner.get("infra_note") or ""), context_token,
        f"decision_id={decision_id}",
        f"conflict_policy={policy_version}",
        f"curator={curator_identity}",
        f"decision_provenance={fingerprint({'curator': curator_identity, 'rationale': rationale, 'decision_id': decision_id})}",
    )))
    row.update({
        "agent": f"curator:{curator_identity}", "run_id": decision_run_id,
        "config_hash": fingerprint({"policy": policy_version, "decision": decision_id}),
        "code_version": policy_version,
    })
    return row


@dataclass(frozen=True)
class ArbitrationResult:
    winner_row_id: str
    superseded_row_ids: tuple[str, ...]
    operation: str
    replayed: bool


def apply_decision(
    ledger: Ledger,
    decision: CuratorDecision,
    *,
    expected_policy: str | None = None,
) -> ArbitrationResult:
    """Apply/replay one exact-key decision atomically, with no key-change path."""
    if expected_policy is not None and decision.policy_version != expected_policy:
        raise ConflictError("curator decision policy differs from the run's declared policy")
    history, key = _checked_participants(
        ledger, decision.participant_row_ids, decision.participant_content_keys,
        context_fingerprint=decision.experimental_context_fingerprint,
    )
    old_rows = [history[row_id] for row_id in decision.participant_row_ids]
    winner = history.get(decision.winner_row_id)
    if winner is None:
        raise ConflictError("decision winner is not among the verified participants")
    new_row = _decision_row(
        winner, decision_id=decision.decision_id, decision_run_id=decision.decision_run_id,
        curator_identity=decision.curator_identity, rationale=decision.rationale,
        policy_version=decision.policy_version, replacement=decision.replacement_row,
        experimental_context_fingerprint=decision.experimental_context_fingerprint,
    )
    try:
        if exact_key(new_row) != key:
            raise ConflictError("decision replacement changes the exact experimental key")
        new_key = exact_key(new_row)
        new_key.require_arbitrable()
    except ContractError as exc:
        raise ConflictError(str(exc)) from exc
    current = [row for row in old_rows if row.get("superseded_by") is None]
    replayed = not current
    try:
        new_id = ledger.supersede_many(list(decision.participant_row_ids), new_row)
    except LedgerError as exc:
        raise ConflictError(f"batch-atomic curator decision refused: {exc}") from exc
    with_decision = dict(decision.to_dict())
    return ArbitrationResult(
        new_id, tuple(decision.participant_row_ids), "decision_winner", replayed,
    )


def apply_correction(
    ledger: Ledger,
    correction: Correction,
    *,
    decision: CuratorDecision | None = None,
    expected_policy: str | None = None,
) -> ArbitrationResult:
    """Correct one identified observation; conservative mode requires a decision."""
    if expected_policy is not None and correction.policy_version != expected_policy:
        raise ConflictError("correction policy differs from the run's declared policy")
    history = _history(ledger)
    predecessor = history.get(correction.predecessor_row_id)
    if predecessor is None:
        raise ConflictError("correction predecessor is absent")
    if content_key(predecessor) != correction.expected_content_key:
        raise ConflictError("correction stable predecessor content key does not match")
    key = _contextual_key(predecessor, correction.experimental_context_fingerprint)
    try:
        key.require_arbitrable()
    except ContractError as exc:
        raise ConflictError(str(exc)) from exc
    if correction.policy_version == POLICY_MANUAL_ONLY and decision is None:
        raise ConflictError("manual_review_only requires an authorised curator decision for corrections")
    curator = correction.correction_provenance.get("curator_identity")
    if not isinstance(curator, str) or not curator.strip():
        raise ConflictError("correction provenance must identify its authorised curator")
    if decision is not None:
        if (
            decision.winner_row_id != correction.predecessor_row_id
            or tuple(decision.participant_row_ids) != (correction.predecessor_row_id,)
            or tuple(decision.participant_content_keys) != (correction.expected_content_key,)
            or decision.replacement_row != correction.replacement_row
            or decision.policy_version != correction.policy_version
            or decision.experimental_context_fingerprint != correction.experimental_context_fingerprint
        ):
            raise ConflictError("curator decision does not exactly authorize this same-observation correction")
        result = apply_decision(ledger, decision, expected_policy=expected_policy)
        return ArbitrationResult(result.winner_row_id, result.superseded_row_ids, "correction_winner", result.replayed)
    new_row = _decision_row(
        predecessor, decision_id=correction.correction_id,
        decision_run_id=correction.correction_id, curator_identity=curator,
        rationale=correction.rationale, policy_version=correction.policy_version,
        replacement=correction.replacement_row, operation="curated_correction",
        experimental_context_fingerprint=correction.experimental_context_fingerprint,
    )
    try:
        if exact_key(new_row) != key:
            raise ConflictError("correction attempts a cross-target, cross-assay or inference change")
        exact_key(new_row).require_arbitrable()
    except ContractError as exc:
        raise ConflictError(str(exc)) from exc
    successor_id = predecessor.get("superseded_by")
    if successor_id is not None:
        successor = history.get(str(successor_id))
        comparable = {key: value for key, value in successor.items() if key not in {"id", "created_at", "superseded_by"}} if successor else None
        expected = dict(new_row)
        if successor is not None and all(successor.get(field) == expected.get(field) for field in expected if field not in {"agent", "run_id", "config_hash", "code_version"}):
            return ArbitrationResult(str(successor_id), (correction.predecessor_row_id,), "correction_winner", True)
        raise ConflictError("correction predecessor already has a different successor")
    try:
        new_id = ledger.supersede(correction.predecessor_row_id, new_row)
    except LedgerError as exc:
        raise ConflictError(f"exact-key correction refused: {exc}") from exc
    return ArbitrationResult(new_id, (correction.predecessor_row_id,), "correction_winner", False)


__all__ = [
    "ArbitrationResult", "apply_correction", "apply_decision", "detect_conflicts", "exact_key",
]
