"""The ingest pipeline: ScreenBatch -> registry + ledger (design goals).

``ingest_screen`` is the single write path through which in-house screen
results enter the workflow. For one campaign batch it

1. refuses to re-ingest the same batch id (design decision 6),
2. resolves the assayed domain through target-curation (the row's
   target identity and sequence ALWAYS come from the curated seed —
   ingest never trusts a caller-supplied sequence; unknown or ambiguous
   targets fail the batch before anything is registered),
3. curates each fragment through chemistry-curation with
   ``source_kind="in_house"`` plus library/plate/well — which both
   enforces the registry's plate/well mandate and makes the compound
   confidential by provenance (design decision 5), and
4. appends one ledger row per screened compound-domain pair (plus the
   KD and ligand-efficiency rows of follow-up measurements) in ONE
   ``Ledger.append`` call — a single atomic transaction per batch
   (design decisions 3, 4 and 7).

Reconciliations of design.md against the archived APIs (archived APIs
win, per the run instructions):

- ``provenance_kind``: design decision 3 wrote ``internal``; the
  archived ledger vocabulary (ledger/schema.py ``PROVENANCE_KINDS``)
  accepts only ``doi``, ``pdb_id``, ``chembl_activity_id``,
  ``internal_plate_well``. Ingest writes ``internal_plate_well``.
- Batch idempotency: design decision 6 described a prefix match on
  ``provenance_ref``; the archived query API supports equality filters
  only. Ingest therefore derives a deterministic ``run_id`` from the
  batch id and refuses when an equality query finds rows for it.
- Definitive KD and ligand-efficiency rows (outcome ``active``) carry
  the batch's screen cutoff as the threshold pair, because the archived
  write-path validation requires threshold_value/threshold_comparator
  on definitive direct_measurement rows; the confidence_reason states
  that the threshold records the primary-screen cutoff in force when
  the hit was called and queued for follow-up.
- Assay method mixture context: "(mixture of N)" is appended to the
  primary screen read (the measurement made on the mixture); the KD/LE
  follow-up rows of a deconvoluted single use the bare experiment type,
  which for a follow-up should name the follow-up method (ITC/SPR/NMR
  titration) per the tabular contract.
"""

from __future__ import annotations

import re
from collections.abc import Mapping
from dataclasses import dataclass

from bromodomain_triage.chemistry import CompoundRegistry, standardise_structure
from bromodomain_triage.ledger import Ledger
from bromodomain_triage.targets import (
    DomainTarget,
    TargetNotFoundError,
    TargetResolutionError,
    TargetSeed,
    resolve,
)

from .affinity import LE_BASIS_TOKEN, LE_TEMPERATURE_K, LE_UNITS, ligand_efficiency
from .errors import BatchAlreadyIngestedError, ScreenValidationError
from .model import ScreenBatch, ScreenObservation

#: Run-record agent identity for every ingested row.
AGENT = "inhouse-screen-ingest"

#: Canonical observable names written to ``assay_observable``.
OBSERVABLE_CSP = "weighted CSP"
OBSERVABLE_KD = "KD"
OBSERVABLE_LE = "ligand_efficiency"

#: Canonical evidence/provenance values for every ingested row (see the
#: module docstring for the provenance_kind reconciliation).
EVIDENCE_TYPE = "direct_measurement"
PROVENANCE_KIND = "internal_plate_well"

#: Threshold comparator in force for the screen cutoff.
CUTOFF_COMPARATOR = ">="

#: ``<UniProt>:<start>-<end>`` (same convention as targets.model).
_TARGET_DOMAIN_ID_RE = re.compile(
    r"^(?P<uniprot>[A-Z0-9]+):(?P<start>[0-9]+)-(?P<end>[0-9]+)$"
)


def _token_number(value: float) -> str:
    """Compact canonical float formatting for infra_note tokens."""
    return f"{value:g}"


@dataclass(frozen=True)
class IngestReport:
    """Summary of one successful ``ingest_screen`` call."""

    batch_id: str
    run_id: str
    target_domain_id: str
    n_observations: int
    n_compounds: int
    row_ids: tuple[str, ...]
    outcome_counts: Mapping[str, int]

    @property
    def n_rows(self) -> int:
        """Number of ledger rows appended for the batch."""
        return len(self.row_ids)


def run_id_for_batch(batch_id: str) -> str:
    """Deterministic ledger run id of a batch (the idempotency key)."""
    return f"{AGENT}:{batch_id}"


def _resolve_domain(batch: ScreenBatch, seed: TargetSeed | None) -> DomainTarget:
    """Resolve the batch's assayed domain through target-curation.

    ``batch.target`` may be a full ``<UniProt>:<start>-<end>`` domain
    identity (boundaries still verified against the curated seed) or a
    bare mention (accession / gene / protein name). A mention resolving
    to more than one curated domain fails loudly naming the candidates —
    ingest never guesses which bromodomain was assayed.
    """
    match = _TARGET_DOMAIN_ID_RE.match(batch.target)
    if match is not None:
        records = resolve(match.group("uniprot"), organism=batch.organism, seed=seed)
        for record in records:
            if record.target_domain_id == batch.target:
                return record
        raise TargetNotFoundError(
            f"batch {batch.batch_id!r}: target domain {batch.target!r} is not"
            " curated; the accession resolves to"
            f" {[r.target_domain_id for r in records]}"
        )
    records = resolve(batch.target, organism=batch.organism, seed=seed)
    if len(records) > 1:
        ids = [r.target_domain_id for r in records]
        raise TargetResolutionError(
            f"batch {batch.batch_id!r}: target mention {batch.target!r}"
            f" resolves to {len(records)} curated domains {ids}; name the"
            " assayed domain explicitly as <UniProt>:<start>-<end> (ingest"
            " never guesses between bromodomains of one protein)"
        )
    return records[0]


def _mixture_sizes(batch: ScreenBatch) -> dict[str, int]:
    """Member count per mixture id within the batch (for assay context)."""
    sizes: dict[str, int] = {}
    for obs in batch.observations:
        if obs.mixture_id:
            sizes[obs.mixture_id] = sizes.get(obs.mixture_id, 0) + 1
    return sizes


def _base_row(
    batch: ScreenBatch,
    obs: ScreenObservation,
    domain: DomainTarget,
    compound_id: str,
    run_id: str,
    mixture_size: int | None,
) -> dict[str, object]:
    """The canonical identity/provenance fields shared by every row kind."""
    assay_method = obs.experiment_type
    if mixture_size is not None and obs.deconvolution_status == "pre":
        # The "(mixture of N)" context marks a measurement made on the
        # mixture itself; a post-deconvolution member naming its origin
        # mixture was measured as a single and keeps the bare experiment
        # type (membership is still recorded in the infra_note token).
        assay_method = f"{obs.experiment_type} (mixture of {mixture_size})"
    infra_tokens = [f"deconvolution={obs.deconvolution_status}"]
    if obs.mixture_id:
        infra_tokens.append(f"mixture_id={obs.mixture_id}")
    return {
        "compound_id": compound_id,
        "target_domain_id": domain.target_domain_id,
        "target_sequence": domain.domain_sequence,
        "assay_method": assay_method,
        "measured_on": domain.target_domain_id,
        "evidence_type": EVIDENCE_TYPE,
        "provenance_kind": PROVENANCE_KIND,
        "provenance_ref": f"{batch.batch_id}/{obs.plate}/{obs.well}",
        "infra_note": " ".join(infra_tokens),
        "agent": AGENT,
        "run_id": run_id,
    }


def _csp_outcome(batch: ScreenBatch, obs: ScreenObservation) -> str:
    """Outcome computation (design decision 2): computed, never transcribed.

    Post-deconvolution singles resolve active/inactive by the cutoff in
    force; pre-deconvolution mixture members above cutoff are
    inconclusive (never active — the perturbing species is unidentified),
    and members of unflagged (below-cutoff) mixtures are inactive.
    """
    csp = obs.csp_ppm
    assert csp is not None  # callers guarantee the observable is present
    if obs.deconvolution_status == "pre" and csp >= batch.cutoff_ppm:
        return "inconclusive"
    return "active" if csp >= batch.cutoff_ppm else "inactive"


def _observation_rows(
    batch: ScreenBatch,
    obs: ScreenObservation,
    domain: DomainTarget,
    compound_id: str,
    run_id: str,
    mixture_size: int | None,
) -> list[dict[str, object]]:
    """Build the ledger rows of one observation: CSP row (when a CSP was
    recorded), then KD and ligand-efficiency rows (when a KD was
    recorded). An observation with neither observable fails the batch
    loudly naming plate/well — a binary-only row is ledger-invalid.
    """
    if obs.csp_ppm is None and obs.kd_mm is None:
        raise ScreenValidationError(
            f"{obs.well_label}: no continuous observable recorded (csp_ppm"
            " and kd_mm are both absent); the ledger preserves continuous"
            " observables, a binary-only screen row cannot be ingested"
        )
    base = _base_row(batch, obs, domain, compound_id, run_id, mixture_size)
    rows: list[dict[str, object]] = []

    if obs.csp_ppm is not None:
        outcome = _csp_outcome(batch, obs)
        reason = (
            f"{obs.experiment_type} in-house screen read"
            f" (deconvolution={obs.deconvolution_status}); weighted CSP vs"
            f" {batch.cutoff_ppm:g} ppm cutoff in force"
        )
        if outcome == "inconclusive":
            reason += (
                f"; above cutoff as a mixture of {mixture_size}"
                " (pre-deconvolution) — the perturbing member is"
                " unidentified, so every member is inconclusive, never active"
            )
        rows.append(
            {
                **base,
                "assay_observable": OBSERVABLE_CSP,
                "outcome": outcome,
                "value": obs.csp_ppm,
                "units": "ppm",
                "threshold_value": batch.cutoff_ppm,
                "threshold_comparator": CUTOFF_COMPARATOR,
                "confidence_reason": reason,
            }
        )

    if obs.kd_mm is not None:
        infra = base["infra_note"]
        if obs.kd_uncertainty_mm is not None:
            infra += f" kd_uncertainty_mm={_token_number(obs.kd_uncertainty_mm)}"
        kd_reason = (
            f"orthogonal KD follow-up ({obs.experiment_type}) of the"
            f" in-house screen hit {obs.well_label}; the threshold pair"
            f" records the primary-screen cutoff in force"
            f" ({batch.cutoff_ppm:g} ppm) when the hit was called"
        )
        rows.append(
            {
                **base,
                "assay_method": obs.experiment_type,
                "assay_observable": OBSERVABLE_KD,
                "outcome": "active",
                "value": obs.kd_mm,
                "units": "mM",
                "threshold_value": batch.cutoff_ppm,
                "threshold_comparator": CUTOFF_COMPARATOR,
                "confidence_reason": kd_reason,
                "infra_note": infra,
            }
        )

        heavy_atoms = standardise_structure(obs.smiles).parent_mol.GetNumAtoms()
        le, le_uncertainty = ligand_efficiency(
            obs.kd_mm, heavy_atoms, obs.kd_uncertainty_mm
        )
        le_tokens = [
            f"le_temperature_k={_token_number(LE_TEMPERATURE_K)}",
            LE_BASIS_TOKEN,
            f"heavy_atom_count={heavy_atoms}",
        ]
        if le_uncertainty is not None:
            le_tokens.insert(0, f"le_uncertainty={_token_number(le_uncertainty)}")
        rows.append(
            {
                **base,
                "assay_method": obs.experiment_type,
                "assay_observable": OBSERVABLE_LE,
                "outcome": "active",
                "value": le,
                "units": LE_UNITS,
                "threshold_value": batch.cutoff_ppm,
                "threshold_comparator": CUTOFF_COMPARATOR,
                "confidence_reason": (
                    "ligand efficiency derived at ingest from the stored KD"
                    f" of {obs.well_label} (|dG|/HA, dG = RT ln KD at"
                    f" {_token_number(LE_TEMPERATURE_K)} K); derived directly"
                    " from the measurement's own KD row"
                ),
                "infra_note": infra + " " + " ".join(le_tokens),
            }
        )
    return rows


def ingest_screen(
    batch: ScreenBatch,
    ledger: Ledger,
    registry: CompoundRegistry,
    seed: TargetSeed | None = None,
) -> IngestReport:
    """Ingest one screening campaign batch into registry and ledger.

    See the module docstring for the full contract. Unknown/ambiguous
    targets, malformed observations, and re-ingestion of an existing
    batch id fail loudly before any ledger write; ledger rows are
    appended in a single atomic transaction (one ledger transaction per
    batch).
    """
    domain = _resolve_domain(batch, seed)
    run_id = run_id_for_batch(batch.batch_id)
    if ledger.query({"run_id": run_id}):
        raise BatchAlreadyIngestedError(batch.batch_id, run_id)

    sizes = _mixture_sizes(batch)
    rows: list[dict[str, object]] = []
    compound_ids: set[str] = set()
    for obs in batch.observations:
        compound_id = registry.curate(
            obs.smiles,
            source_kind="in_house",
            library_or_catalogue=obs.library,
            plate=obs.plate,
            well=obs.well,
            note=f"in-house screen batch {batch.batch_id}",
        )
        compound_ids.add(compound_id)
        mixture_size = sizes.get(obs.mixture_id) if obs.mixture_id else None
        rows.extend(
            _observation_rows(batch, obs, domain, compound_id, run_id, mixture_size)
        )

    row_ids = ledger.append(rows)
    counts: dict[str, int] = {}
    for row in rows:
        outcome = str(row["outcome"])
        counts[outcome] = counts.get(outcome, 0) + 1
    return IngestReport(
        batch_id=batch.batch_id,
        run_id=run_id,
        target_domain_id=domain.target_domain_id,
        n_observations=len(batch.observations),
        n_compounds=len(compound_ids),
        row_ids=tuple(row_ids),
        outcome_counts=counts,
    )
