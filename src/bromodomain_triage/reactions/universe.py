"""Frozen, content-addressed projection of qualifying ledger evidence."""
from __future__ import annotations

from collections import Counter
from dataclasses import asdict, dataclass
import json
import math
import os
import tempfile
from pathlib import Path

from bromodomain_triage.orchestration.models import canonical_json, fingerprint
from bromodomain_triage.targets.seed import load_seed
from .materialize import Materialization, verify_pins

# Restrict measurements to known affinity/competition quantities. A source's
# generic molar readout is not enough to prove a binding measurement.
BINDING_TYPES = frozenset({"ki", "kd", "ic50", "pki", "pkd", "pic50", "plogki", "plogic50", "-log(ki)", "-log(kd)", "-log(ic50)"})


@dataclass(frozen=True)
class EvidenceFilter:
    evidence_types: tuple[str, ...] = ("direct_measurement", "structural_pose")
    minimum_pactivity: float = 6.0

    def __post_init__(self):
        if not self.evidence_types or not set(self.evidence_types) <= {"direct_measurement", "structural_pose"}:
            raise ValueError("unsupported evidence types")
        if isinstance(self.minimum_pactivity, bool) or not math.isfinite(self.minimum_pactivity):
            raise ValueError("minimum_pactivity must be finite")
        object.__setattr__(self, "evidence_types", tuple(sorted(set(self.evidence_types))))


def _satisfies_threshold(record: dict, threshold: float) -> bool:
    """Require the entire reported interval to meet the potency threshold."""
    value = record.get("normalised_pactivity")
    if not isinstance(value, (int, float)) or isinstance(value, bool) or not math.isfinite(value) or value < threshold:
        return False
    relation = (record.get("reported_relation") or "=").strip()
    if relation in {"=", "~"}:
        return True
    if record.get("pactivity_basis") == "pre_normalised":
        return relation in {">", ">=", "≥"}
    if record.get("pactivity_basis") == "molar_conversion":
        return relation in {"<", "<=", "≤"}
    return False


@dataclass(frozen=True)
class UniverseSnapshot:
    digest: str
    path: Path
    # Immutable JSON representation, so callers cannot mutate the run state.
    _json: str

    @property
    def document(self) -> dict:
        return json.loads(self._json)

    @property
    def public_compound_ids(self) -> frozenset[str]:
        return frozenset(item["compound_id"] for item in self.document["members"] if item["egress_classification"] == "public")


def freeze_universe(root, ledger, registry, materialization: Materialization, *, evidence_filter: EvidenceFilter, snapshot_dir) -> UniverseSnapshot:
    verify_pins(root, materialization.pins)
    seed = load_seed(Path(root) / "data/targets/targets_seed.json")
    domains = {d.target_domain_id: d for d in seed.records}
    counts = Counter()
    members = []
    for row in ledger.query():
        reason = None
        trace = materialization.provenance.get(row["id"])
        domain = domains.get(row["target_domain_id"])
        if row["evidence_type"] not in evidence_filter.evidence_types:
            reason = "evidence_type_excluded"
        elif row["outcome"] != "active":
            reason = "not_active"
        elif not domain or row["target_sequence"] != domain.domain_sequence or row["measured_on"] != domain.target_domain_id:
            reason = "domain_identity_unverified"
        elif "domain_attribution_unverified" in str(row.get("infra_note") or ""):
            reason = "domain_attribution_unverified"
        elif not trace:
            reason = "upstream_record_unavailable"
        elif row["evidence_type"] == "direct_measurement":
            rec = trace["record"]
            if trace["kind"] != "bioactivity" or rec.get("assay_type") != "B" or str(rec.get("reported_type") or "").strip().casefold() not in BINDING_TYPES:
                reason = "binding_assay_not_established"
            elif not _satisfies_threshold(rec, evidence_filter.minimum_pactivity):
                reason = "potency_not_certified"
        elif trace["kind"] != "structure" or not trace["record"].get("retained") or not trace["record"].get("contact_count"):
            reason = "complex_not_resolved"
        if reason:
            counts[reason] += 1
            continue
        compound = registry.get_compound(row["compound_id"])
        if not compound:
            counts["compound_not_registered"] += 1
            continue
        is_confidential = bool(registry.inhouse_compound_ids_on_skeleton(row["compound_id"][:14]))
        members.append({"compound_id": row["compound_id"], "parent_smiles": compound["parent_smiles"], "egress_classification": "confidential" if is_confidential else "public", "target": domain.to_dict(), "target_domain_id": domain.target_domain_id, "taxon_id": None, "organism_resolution_status": "taxon_unavailable", "evidence_type": row["evidence_type"], "ledger_row_id": row["id"], "source": trace["source"], "source_record_id": trace["source_record_id"]})
        counts["included_evidence_rows"] += 1
    members.sort(key=lambda m: (m["compound_id"], m["target_domain_id"], m["evidence_type"], m["source"], m["source_record_id"], m["ledger_row_id"]))
    document = {"schema_version": 1, "inputs": materialization.pins, "materialization_config": materialization.config, "materialization_counts": materialization.counts, "evidence_filter": asdict(evidence_filter), "counts": dict(sorted(counts.items())), "members": members}
    encoded = canonical_json(document)
    digest = fingerprint(document)
    directory = Path(snapshot_dir)
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / (digest + ".json")
    fd, temporary = tempfile.mkstemp(prefix=".snapshot-", dir=directory)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            handle.write(encoded + "\n")
            handle.flush()
            os.fsync(handle.fileno())
        try:
            os.link(temporary, path)
        except FileExistsError:
            if path.read_text(encoding="utf-8") != encoded + "\n":
                raise ValueError("existing snapshot does not match its digest")
    finally:
        os.unlink(temporary)
    return UniverseSnapshot(digest, path, encoded)


def load_universe(snapshot_dir, digest: str) -> UniverseSnapshot:
    """Resolve an output row's universe digest and verify the full snapshot."""
    import re
    if not isinstance(digest, str) or not re.fullmatch(r"[0-9a-f]{64}", digest):
        raise ValueError("invalid universe digest")
    path = Path(snapshot_dir) / (digest + ".json")
    document = json.loads(path.read_text(encoding="utf-8"))
    if document.get("schema_version") != 1 or fingerprint(document) != digest:
        raise ValueError("universe snapshot integrity failure")
    return UniverseSnapshot(digest, path, canonical_json(document))
