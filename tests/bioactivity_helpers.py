"""Shared helpers for bioactivity-db-mining tests (not a test module)."""

from __future__ import annotations

import json
import re
import urllib.parse
from pathlib import Path

from bromodomain_triage.targets.model import DomainTarget
from bromodomain_triage.targets.seed import TargetSeed

FIXTURES = Path(__file__).parent / "fixtures" / "bioactivity"

#: Synthetic-but-accession-real fixtures: BRD4 (human, two seeded domains
#: — the prompt's own multi-domain case), Candida albicans Bdf1 (two
#: domains — organism coverage row tests) and Q5HYC2 (curated but
#: unmapped in ChEMBL per the 2026-10-31 recon). Sequences are dummy
#: amino-acid strings of the real seeded lengths (fixtures only).
BRD4_BD1 = DomainTarget(
    accession="O60885",
    start=58,
    end=169,
    domain_sequence="A" * (169 - 58 + 1),
    organism="Homo sapiens",
    protein_name="Bromodomain-containing protein 4",
    interpro_match_id="IPR001487",
    source="synthetic test fixture",
    retrieved_at="2026-10-31",
    gene_names=("BRD4",),
)
BRD4_BD2 = DomainTarget(
    accession="O60885",
    start=349,
    end=460,
    domain_sequence="A" * (460 - 349 + 1),
    organism="Homo sapiens",
    protein_name="Bromodomain-containing protein 4",
    interpro_match_id="IPR001487",
    source="synthetic test fixture",
    retrieved_at="2026-10-31",
    gene_names=("BRD4",),
)
CABDF1_BD1 = DomainTarget(
    accession="Q5A4W8",
    start=206,
    end=317,
    domain_sequence="C" * (317 - 206 + 1),
    organism="Candida albicans (strain SC5314 / ATCC MYA-2876)",
    protein_name="Bromodomain-containing factor 1",
    interpro_match_id="IPR001487",
    source="synthetic test fixture",
    retrieved_at="2026-10-31",
    gene_names=("BDF1",),
)
UNMAPPED_TARGET = DomainTarget(
    accession="Q5HYC2",
    start=13,
    end=124,
    domain_sequence="S" * (124 - 13 + 1),
    organism="Homo sapiens",
    protein_name="Phospholipid phosphatase 3",
    interpro_match_id="IPR001487",
    source="synthetic test fixture",
    retrieved_at="2026-10-31",
    gene_names=("PPAPDC1A",),
)

#: AID fixtures: 1806433 has a small concise table; 2662 simulates the
#: HTS-scale AIDs skipped by the truncation policy.
AID_SMALL = 1806433
AID_BIG = 2662


def make_seed() -> TargetSeed:
    return TargetSeed(
        schema_version=1,
        built_at="2026-10-31T00:00:00+00:00",
        retrieval_date="2026-10-31",
        records=(BRD4_BD1, BRD4_BD2, CABDF1_BD1, UNMAPPED_TARGET),
    )


def read_fixture(name: str) -> dict:
    with open(FIXTURES / name, encoding="utf-8") as handle:
        return json.load(handle)


def fake_request(url: str) -> bytes:
    """Deterministic offline stand-in for the online transport.

    Serves the committed fixtures keyed by URL shape; raises
    :class:`~bromodomain_triage.bioactivity.errors.SourceNotFoundError`
    for the PubChem 404 (unmapped accession) — exactly what the real
    transport raises, since this callable replaces it wholesale.
    """
    from bromodomain_triage.bioactivity.errors import SourceNotFoundError

    if "/chembl/api/data/target.json?" in url:
        accession = urllib.parse.parse_qs(urllib.parse.urlparse(url).query)[
            "target_components__accession"
        ][0]
        if accession == "O60885":
            return json.dumps(read_fixture("chembl_target_lookup_mapped.json")).encode()
        return json.dumps(read_fixture("chembl_target_lookup_unmapped.json")).encode()
    if "/chembl/api/data/activity.json?" in url:
        return json.dumps(read_fixture("chembl_activities_page.json")).encode()
    if "/assay/target/accession/" in url:
        accession = re.search(r"/accession/([^/]+)/", url).group(1)
        if accession == "O60885":
            return json.dumps(read_fixture("pubchem_aids.json")).encode()
        raise SourceNotFoundError(f"no match at {url} (HTTP 404)")
    if "/assay/aid/1806433/summary/JSON" in url:
        return json.dumps(read_fixture("pubchem_summary_small.json")).encode()
    if "/assay/aid/2662/summary/JSON" in url:
        return json.dumps(read_fixture("pubchem_summary_big.json")).encode()
    if "/assay/aid/1806433/concise/JSON" in url:
        return json.dumps(read_fixture("pubchem_concise.json")).encode()
    if "/property/ConnectivitySMILES" in url:
        return json.dumps(read_fixture("pubchem_cidprops.json")).encode()
    if "/rest/getLigandsByUniprots" in url:
        accession = urllib.parse.parse_qs(urllib.parse.urlparse(url).query)["uniprot"][0]
        if accession == "O60885":
            return json.dumps(read_fixture("bindingdb_affinities.json")).encode()
        return json.dumps(read_fixture("bindingdb_empty.json")).encode()
    raise AssertionError(f"unexpected URL in offline test: {url}")
