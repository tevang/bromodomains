"""Ledger writer: mined structural poses as evidence rows (decision 10).

For retained, domain-contacting ligands whose chain resolves to a seeded
target domain, :func:`write_structural_pose_rows` writes
``structural_pose`` evidence through the canonical ledger API — the only
inter-agent channel (project conventions). Row shape (design decision 10;
threshold pair not applicable to structural_pose per the archived ledger
validation — ``value``/``units`` and ``threshold_value``/
``threshold_comparator`` are required for ``direct_measurement`` only):

- ``assay_method="crystallographic pose"``,
  ``assay_observable="domain contacts within 4.5A"``, ``outcome=active``
  (the ligand is modelled in the entry's domain chain);
- ``measured_on`` = the construct's resolved seeded domain id (construct
  contacts recorded verbatim; construct-vs-domain flagging rides the
  target-curation construct registry when boundaries are reportable);
- ``provenance_kind=pdb_id``,
  ``provenance_ref="<pdb_id>/<ccd>/<domain_chain>"``;
- ``infra_note`` tokens: ``contacts=<n>``, ``kac_asn=<bool|undetected>``,
  ``campaign=<id|none>``, ``ccd=<CCD>``.

Ligand identity goes through :meth:`CompoundRegistry.curate` (chemistry is
the single structure-identity point): ``source_kind="pdb"`` aliases with
``library_or_catalogue="PDB/CCD:<ccd>"`` and no plate/well (required only
for ``in_house`` aliases per archived chemistry validation).

Writes are batch-atomic (one ledger transaction) and idempotent by
provenance: rows whose ``provenance_ref`` already has a non-superseded
structural_pose row are skipped, so re-runs never duplicate evidence.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field

from bromodomain_triage.chemistry import CompoundRegistry
from bromodomain_triage.chemistry.standardise import standardise_structure
from bromodomain_triage.ledger import Ledger
from bromodomain_triage.ledger.errors import LedgerError
from bromodomain_triage.targets.seed import TargetSeed, load_seed

#: Agent identity recorded on this capability's ledger rows.
AGENT = "structure-evidence-mining"

#: Canonical structural_pose assay fields (design decision 10).
ASSAY_METHOD = "crystallographic pose"
ASSAY_OBSERVABLE = "domain contacts within 4.5A"
EVIDENCE_TYPE = "structural_pose"
PROVENANCE_KIND = "pdb_id"
OUTCOME = "active"


@dataclass
class LedgerWriteReport:
    """Outcome of a structural_pose write batch."""

    written_ids: list[str] = field(default_factory=list)
    skipped: list[dict] = field(default_factory=list)


def write_structural_pose_rows(
    records: Sequence[Mapping[str, object]],
    ledger: Ledger,
    registry: CompoundRegistry,
    *,
    seed: TargetSeed | None = None,
    agent: str = AGENT,
    run_id: str,
    config_hash: str | None = None,
    code_version: str | None = None,
) -> LedgerWriteReport:
    """Write structural_pose rows for mined records through the ledger.

    Rows are validated by the canonical ledger write path (archived
    ``validate_row`` — the batch fails atomically listing every
    violation). Re-runs are skipped by provenance (idempotent): a record
    whose ``provenance_ref`` already carries a non-superseded
    structural_pose row is skipped with reason ``already_ledgered``.
    Records that are excluded, contact-free, unmapped, or whose CCD has no
    SMILES descriptor never reach the ledger (decisions 2, 4, 10) and are
    listed with their reason.
    """
    seed = seed or load_seed()
    domains = {d.target_domain_id: d for d in seed.records}
    report = LedgerWriteReport()
    rows: list[dict] = []
    for record in records:
        provenance_ref: str | None = None

        def _skip(reason: str) -> None:
            report.skipped.append(
                {
                    "pdb_id": record.get("pdb_id"),
                    "ccd": record.get("ccd"),
                    "ligand_instance": record.get("ligand_instance"),
                    "provenance_ref": provenance_ref,
                    "reason": reason,
                }
            )

        if not record.get("retained"):
            _skip(f"excluded:{record.get('exclusion_reason')}")
            continue
        if not record.get("target_domain_id") or not record.get("contact_count"):
            _skip(f"not_ledgerable:{record.get('skip_reason') or 'no_contacts'}")
            continue
        smiles = record.get("smiles")
        if not smiles:
            _skip("no_ccd_smiles")
            continue
        domain = domains.get(str(record["target_domain_id"]))
        if domain is None:
            _skip("domain_not_in_seed")
            continue
        provenance_ref = f"{record['pdb_id']}/{record['ccd']}/{record['domain_chain']}"
        existing = ledger.query(
            {
                "provenance_kind": PROVENANCE_KIND,
                "provenance_ref": provenance_ref,
                "evidence_type": EVIDENCE_TYPE,
            },
            include_superseded=True,
        )
        current = [row for row in existing if row.get("superseded_by") is None]
        if len(current) > 1:
            raise LedgerError(f"{provenance_ref}: ambiguous current structural-pose history")
        # Registry curation and deterministic row construction normally happen
        # only for a new assertion.  With history present, standardisation is a
        # pure equivalent for checking whether replay is stale or contradictory;
        # it must not create aliases merely to inspect an existing row.
        compound_id = (
            standardise_structure(str(smiles)).inchikey if existing else registry.curate(
                str(smiles),
                source_kind="pdb",
                library_or_catalogue=f"PDB/CCD:{record['ccd']}",
                note=f"pdb_id={record['pdb_id']}",
            )
        )
        kac_asn = record.get("contacts_kac_asn")
        kac_asn_token = (
            str(kac_asn).lower() if kac_asn is not None else "undetected"
        )
        row = {
            "compound_id": compound_id,
            "target_domain_id": str(record["target_domain_id"]),
            "target_sequence": domain.domain_sequence,
            "assay_method": ASSAY_METHOD,
            "assay_observable": ASSAY_OBSERVABLE,
            "outcome": OUTCOME,
            "measured_on": str(record["target_domain_id"]),
            "evidence_type": EVIDENCE_TYPE,
            "confidence_reason": (
                "direct crystallographic observation of the ligand"
                " bound to the seeded bromodomain in PDB entry"
                f" {record['pdb_id']}; contacts mapped to UniProt"
                " numbering via struct_ref_seq"
            ),
            "provenance_kind": PROVENANCE_KIND,
            "provenance_ref": provenance_ref,
            "infra_note": (
                f"contacts={record['contact_count']}"
                f" kac_asn={kac_asn_token}"
                f" campaign={record.get('campaign') or 'none'}"
                f" ccd={record['ccd']}"
            ),
            "agent": agent,
            "run_id": run_id,
            "config_hash": config_hash,
            "code_version": code_version,
        }
        if existing:
            comparable = (
                "compound_id", "target_domain_id", "target_sequence", "assay_method",
                "assay_observable", "outcome", "measured_on", "evidence_type",
                "confidence_reason", "provenance_kind", "provenance_ref", "infra_note",
            )

            def same_observation(stored):
                return all(stored.get(field) == row[field] for field in comparable)

            if current and same_observation(current[0]):
                _skip("already_ledgered")
                continue
            if any(same_observation(stored) for stored in existing):
                # The exact stale candidate remains in history. Never resurrect
                # it beside an authorised correction, whether a current successor
                # is visible in this provenance query or its key was corrected.
                _skip("superseded" if not current else "corrected_current_present")
                continue
            if current and current[0].get("run_id") == run_id:
                # Multiple deposited ligand instances can intentionally share the
                # stable PDB/CCD/chain citation key while differing in contacts or
                # standardised identity (for example 22HA/A1FFR/A and 6FIC/DKH/T).
                # A current row written by this same replay has first-record-wins
                # legacy semantics. A differing pre-existing/corrected current row
                # remains contradictory and is never silently reconciled away.
                _skip("already_ledgered")
                continue
            raise LedgerError(
                f"{provenance_ref}: existing structural-pose history contradicts replay content"
            )
        rows.append(row)
    if rows:
        report.written_ids = ledger.append(rows)
    return report
