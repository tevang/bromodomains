"""Measured strength from the one sanctioned disclosed-screen export.

No KD is read from the public stores or from a triage ledger. The CSV is loaded
through the change-4 ingest reader; LE is recomputed with that capability's
fixed constants, and its content-key citation resolves to the KD row written
by the same ingest path during a fresh report replay.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from bromodomain_triage.chemistry import CompoundRegistry, standardise_structure
from bromodomain_triage.chemotypes.matches import load_fixture_hits
from bromodomain_triage.ingest import (
    EVIDENCE_TYPE,
    PROVENANCE_KIND,
    ingest_screen,
    ligand_efficiency,
    load_screen_csv,
)
from bromodomain_triage.ingest.model import ScreenBatch
from bromodomain_triage.ledger import Ledger
from bromodomain_triage.targets import TargetSeed, load_seed

REPO_ROOT = Path(__file__).resolve().parents[3]
SCREEN_EXTRACT_PATH = (
    REPO_ROOT / "data" / "ingest" / "disclosed_hit_screen_extract.csv"
)
BATCH_ID = "DSI-2026-01"
TARGET_DOMAIN_ID = "Q5A4W8:383-494"
CUTOFF_PPM = 0.10
SCREENED_AT = "2026-01-20"


@dataclass(frozen=True)
class HitStrength:
    """Nullable measured affinity plus resolved/derivable ledger content keys."""

    hit: str
    compound_id: str
    measured_kd_mm: float | None
    kd_uncertainty_mm: float | None
    ligand_efficiency: float | None
    screen_evidence_ref: dict[str, str]
    kd_evidence_ref: dict[str, str] | None

    @property
    def measured_kd_um(self) -> float | None:
        return None if self.measured_kd_mm is None else self.measured_kd_mm * 1000.0


def _evidence_ref(
    compound_id: str,
    plate: str,
    well: str,
    assay_observable: str,
    batch_id: str = BATCH_ID,
) -> dict[str, str]:
    return {
        "evidence_type": EVIDENCE_TYPE,
        "provenance_kind": PROVENANCE_KIND,
        "provenance_ref": f"{batch_id}/{plate}/{well}",
        "compound_id": compound_id,
        "target_domain_id": TARGET_DOMAIN_ID,
        # D6's NMR and SPR rows intentionally share plate/well provenance.
        # The observable disambiguator preserves exactly-once resolution.
        "assay_observable": assay_observable,
    }


def load_disclosed_hit_batch(
    path: str | Path = SCREEN_EXTRACT_PATH,
) -> ScreenBatch:
    """Read only the disclosed screen CSV with its fixed campaign metadata."""

    return load_screen_csv(
        path,
        batch_id=BATCH_ID,
        target=TARGET_DOMAIN_ID,
        cutoff_ppm=CUTOFF_PPM,
        screened_at=SCREENED_AT,
        description="CaBdf1-BD2 DSI-poised screen, disclosed-hit extract",
    )


def ingest_disclosed_hit_extract(
    ledger: Ledger,
    registry: CompoundRegistry,
    *,
    seed: TargetSeed | None = None,
    path: str | Path = SCREEN_EXTRACT_PATH,
):
    """Ingest the sanctioned export through the canonical atomic write path."""

    return ingest_screen(
        load_disclosed_hit_batch(path), ledger, registry, seed or load_seed()
    )


def load_disclosed_hit_strengths(
    path: str | Path = SCREEN_EXTRACT_PATH,
    *,
    fixture_csv: str | Path | None = None,
) -> dict[str, HitStrength]:
    """Return strengths for every disclosed hit, sourced exclusively from *path*.

    The path parameter exists for deterministic tests, not as a fallback chain:
    callers supply either the sanctioned file or a verbatim test copy. Unknown
    hits, differing structures, repeated NMR/KD reads, or a missing D6 anchor
    fail the report rather than allowing another source to fill the gap.
    """

    batch = load_disclosed_hit_batch(path)
    fixture = {
        hit.hit: hit
        for hit in (load_fixture_hits() if fixture_csv is None else load_fixture_hits(fixture_csv))
    }
    grouped: dict[str, list] = {hit: [] for hit in fixture}
    for observation in batch.observations:
        if observation.well_label not in fixture:
            raise ValueError(f"screen extract contains undisclosed hit {observation.well_label!r}")
        expected_smiles = fixture[observation.well_label].smiles
        if standardise_structure(observation.smiles).inchikey != standardise_structure(
            expected_smiles
        ).inchikey:
            raise ValueError(f"screen extract structure differs for {observation.well_label}")
        grouped[observation.well_label].append(observation)

    strengths: dict[str, HitStrength] = {}
    for hit in fixture:
        observations = grouped[hit]
        nmr = [observation for observation in observations if observation.csp_ppm is not None]
        kd = [observation for observation in observations if observation.kd_mm is not None]
        if len(nmr) != 1 or len(observations) != len(nmr) + len(kd) or len(kd) > 1:
            raise ValueError(
                f"{hit}: expected exactly one NMR read and at most one KD read"
            )
        compound_id = standardise_structure(nmr[0].smiles).inchikey
        screen_ref = _evidence_ref(
            compound_id, nmr[0].plate, nmr[0].well, "weighted CSP"
        )
        if not kd:
            strengths[hit] = HitStrength(
                hit, compound_id, None, None, None, screen_ref, None
            )
            continue
        measurement = kd[0]
        le, _ = ligand_efficiency(
            measurement.kd_mm,
            standardise_structure(measurement.smiles).parent_mol.GetNumAtoms(),
            measurement.kd_uncertainty_mm,
        )
        strengths[hit] = HitStrength(
            hit=hit,
            compound_id=compound_id,
            measured_kd_mm=measurement.kd_mm,
            kd_uncertainty_mm=measurement.kd_uncertainty_mm,
            ligand_efficiency=le,
            screen_evidence_ref=screen_ref,
            kd_evidence_ref=_evidence_ref(
                compound_id, measurement.plate, measurement.well, "KD"
            ),
        )

    d6 = strengths["Plate 11 D6"]
    if d6.measured_kd_mm != 1.138 or d6.kd_uncertainty_mm != 0.124:
        raise ValueError("the sanctioned D6 KD 1.138 +/- 0.124 mM anchor is absent")
    return strengths


__all__ = [
    "BATCH_ID",
    "CUTOFF_PPM",
    "HitStrength",
    "SCREENED_AT",
    "SCREEN_EXTRACT_PATH",
    "TARGET_DOMAIN_ID",
    "ingest_disclosed_hit_extract",
    "load_disclosed_hit_batch",
    "load_disclosed_hit_strengths",
]
