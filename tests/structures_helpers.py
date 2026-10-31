"""Shared helpers for structure-evidence-mining tests (not a test module)."""

from __future__ import annotations

from pathlib import Path

from bromodomain_triage.targets.model import DomainTarget
from bromodomain_triage.targets.seed import TargetSeed

FIXTURES = Path(__file__).parent / "fixtures" / "structures"

#: Synthetic 8-residue bromodomain used by the synthetic mmCIF fixture:
#: sequence "AAAAYNAA", the conserved YN Asn at index 5 (UniProt 105;
#: fractional position 6/8 = 0.75, inside the tolerated detector window).
FIXTURE_DOMAIN = DomainTarget(
    accession="P12346",
    start=100,
    end=107,
    domain_sequence="AAAAYNAA",
    organism="Test organism",
    protein_name="Mini domain protein",
    interpro_match_id="IPR001487",
    source="synthetic test fixture",
    retrieved_at="2026-10-31",
    gene_names=("TGT1",),
)

#: A second unseeded-accession domain is deliberately absent: chain B of the
#: fixture maps to QZZZZ9, which is NOT in this seed.


def make_seed() -> TargetSeed:
    return TargetSeed(
        schema_version=1,
        built_at="2026-10-31T00:00:00+00:00",
        retrieval_date="2026-10-31",
        records=(FIXTURE_DOMAIN,),
    )


def read_fixture(name: str) -> str:
    with open(FIXTURES / name, encoding="utf-8") as handle:
        return handle.read()
