"""Engine tests on the synthetic mmCIF fixture (tasks 2.2, 3.4):

exclusion classes + heavy-atom floor with reasons; contact distances and
counts (4.5 Å heavy-atom cutoff); UniProt mapping via struct_ref_seq
including the offset (tagged) chain; insertion-coded and unmapped chains;
KAc-Asn detection positive and negative; RCSB client response parsing
(offline, recorded payloads).
"""

from __future__ import annotations

import json

import pytest

from bromodomain_triage.structures.errors import RcsbError
from bromodomain_triage.structures.exclusions import (
    HEAVY_ATOM_FLOOR,
    exclusion_reason,
)
from bromodomain_triage.structures.kac_asn import (
    KAC_ASN_BASIS_AMBIGUOUS,
    KAC_ASN_BASIS_HEURISTIC,
    KAC_ASN_BASIS_UNDETECTED,
    locate_kac_asn,
)
from bromodomain_triage.structures.mmcif import (
    compute_chain_contacts,
    parse_mmcif,
)
from bromodomain_triage.structures import rcsb
from bromodomain_triage.structures.rcsb import (
    parse_ccd_smiles,
    parse_search_response,
)
from tests.structures_helpers import read_fixture


@pytest.fixture(scope="module")
def parsed():
    return parse_mmcif("9ZZZ", read_fixture("mini_9ZZZ.cif"))


# --- exclusion engine (decision 5) --------------------------------------


@pytest.mark.parametrize(
    "ccd, atoms, expected",
    [
        ("GOL", 6, ("list:GOL", "cryoprotectant")),
        ("na", 1, ("list:NA", "ion")),  # ids normalised upper-case
        ("SO4", 5, ("list:SO4", "ion")),
        ("EPE", 13, ("list:EPE", "buffer")),
        ("DMS", 4, ("list:DMS", "cryoprotectant")),
        ("BOG", 20, ("list:BOG", "detergent")),
        ("PG0", 4, ("list:PG0", "cryoprotectant")),
        ("FAD", 53, ("cofactor:FAD", "cofactor")),
        ("FAD", 2, ("cofactor:FAD", "cofactor")),  # cofactors regardless of size
        ("PLP", 15, ("cofactor:PLP", "cofactor")),
        ("UNK", 3, ("heavy_atom_floor:3", "heavy_atom_floor")),
        ("XYZ", 4, ("heavy_atom_floor:4", "heavy_atom_floor")),
        ("UNK", HEAVY_ATOM_FLOOR, None),  # unlisted at/above the floor: kept
        ("LGD", 6, None),
        ("GWA", 16, None),
    ],
)
def test_exclusion_reasons(ccd, atoms, expected):
    assert exclusion_reason(ccd, atoms) == expected


# --- contact engine on the synthetic fixture ----------------------------


def test_parse_entry_shapes(parsed):
    assert parsed.pdb_id == "9ZZZ"
    assert "XChem fragment screen" in parsed.title
    # 9 non-polymer ligand instances; waters never enumerated.
    by_ccd = {lig.comp_id: lig for lig in parsed.ligands}
    assert sorted(by_ccd) == ["FAD", "FAR", "GOL", "INS", "LGA", "LGD", "NA", "NMP", "UNK"]
    assert by_ccd["LGD"].heavy_atom_count == 6
    # Chains: A (seeded, tagged), B (unseeded), C (insertion), D (unmapped).
    assert sorted(parsed.chains) == ["A", "B", "C", "D"]
    assert len(parsed.chains["A"].residues) == 8


def test_contacts_and_uniprot_mapping_with_offset(parsed):
    ligand = next(l for l in parsed.ligands if l.comp_id == "LGD")
    contact = compute_chain_contacts(parsed, ligand, parsed.chains["A"])
    # GLY tag (label 1) is unaligned: only labels 2..8 map to UniProt
    # 101..107 — the offset mapping works (decision 4).
    assert contact.mapped is True
    assert contact.accession == "P12346"
    assert contact.contacts_label == (5, 6)  # TYR 104 and the KAc ASN 105
    assert contact.contacts_uniprot == {5: 104, 6: 105}


def test_contacts_cutoff_is_sharp(parsed):
    from bromodomain_triage.structures.mmcif import LigandInstance

    # An atom exactly at 4.5 Å counts; one at 4.51 does not.
    base = parsed.chains["A"].residues[6]  # ASN at (-6, 3, 0)
    near = LigandInstance("Z", "Z", "9", "TST", "9", ((-10.5, 3.0, 0.0),))
    far = LigandInstance("Z", "Z", "9", "TST", "9", ((-10.51, 3.0, 0.0),))
    assert compute_chain_contacts(parsed, near, parsed.chains["A"]).contacts_label == (6,)
    assert compute_chain_contacts(parsed, far, parsed.chains["A"]).contacts_label == ()


# --- KAc-Asn detector (decision 6) ---------------------------------------


@pytest.mark.parametrize(
    "sequence, expected",
    [
        ("AAAAYNAA", (5, KAC_ASN_BASIS_HEURISTIC)),  # N at idx 5, frac 0.75
        ("AAYNAAAA", (3, KAC_ASN_BASIS_HEURISTIC)),  # frac 0.625
        ("YNAAAAAA", (None, KAC_ASN_BASIS_UNDETECTED)),  # frac 0.25 outside window
        ("AAYNYNAA", (None, KAC_ASN_BASIS_AMBIGUOUS)),  # fracs 0.5 and 0.75
        ("AAAAAAAA", (None, KAC_ASN_BASIS_UNDETECTED)),
    ],
)
def test_kac_asn_detector(sequence, expected):
    assert locate_kac_asn(sequence) == expected


# --- RCSB client parsing layer (offline, recorded payloads) --------------


def test_parse_search_response_fixture():
    body = json.loads(read_fixture("search_response.json"))
    assert parse_search_response(body) == ["5QIA", "5R4Z"]


def test_search_zero_match_204_yields_empty():
    """The Search API answers zero-match POSTs with HTTP 204 (empty body);
    ``_request`` maps that to ``{}`` and the search helpers to ``[]``."""
    def empty(url, payload):
        assert payload is not None  # 204 semantics apply to POSTs only
        return b"{}"

    assert rcsb.search_exact_structure("Cc1ccccc1", request=empty) == []
    assert rcsb.search_pfam_entries(request=empty) == []


def test_parse_search_response_refuses_truncated_page():
    body = {"result_set": [{"identifier": "5R4Z"}], "total_count": 5000}
    with pytest.raises(RcsbError, match="truncate"):
        parse_search_response(body)


def test_parse_ccd_smiles_prefers_canonical():
    smiles = parse_ccd_smiles(read_fixture("ccd_GWX.cif"))
    assert smiles == "COCC(=O)Nc1cccc(NC(C)=O)c1"


def test_parse_ccd_smiles_none_when_undescribed():
    assert parse_ccd_smiles(read_fixture("ccd_no_descriptor.cif")) is None
