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
        # Review round 1 (F4): redox agents and the [0-9]{1,2}PG PEG
        # family — DTT was observed retained with kac_asn=true in 1X0J,
        # 1PG (14 HA, above the floor) retained in 6Z8P.
        ("DTT", 8, ("list:DTT", "redox")),
        ("TCE", 9, ("list:TCE", "redox")),
        ("BME", 5, ("list:BME", "redox")),
        ("TFA", 6, ("list:TFA", "buffer")),
        ("1PG", 14, ("list:1PG", "peg_family")),
        ("PG13", 10, ("list:PG13", "peg_family")),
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
    # Homology atom-model extension: names/altlocs coexist with the original
    # coordinate records and do not alter the contact substrate.
    records = parsed.chains["A"].named_atoms(2)
    assert [(a.atom_name, a.alt_id) for a in records] == [("CA", "")]
    assert [a.xyz for a in records] == parsed.chains["A"].residues[2][1]


def test_polymer_named_atoms_keep_primary_altloc_only():
    text = read_fixture("mini_9ZZZ.cif").replace(
        "ATOM   1  C CA  . GLY", "ATOM   1  C CA  B GLY", 1
    )
    parsed = parse_mmcif("9ZZZ", text)
    assert 1 not in parsed.chains["A"].residues
    assert parsed.chains["A"].named_atoms(1) == ()


def test_ligand_named_atoms_follow_selected_altloc():
    parsed = parse_mmcif("9ZZY", read_fixture("mini_9ZZY.cif"))
    ligand = next(l for l in parsed.ligands if l.comp_id == "ALT")
    assert [a.atom_name for a in ligand.atom_records] == [f"C{i}" for i in range(1, 7)]
    assert {a.alt_id for a in ligand.atom_records} == {"B"}
    assert [a.xyz for a in ligand.atom_records] == list(ligand.atoms)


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


def test_segments_resolved_via_auth_strand_id():
    """pdbx_strand_id is the AUTH chain id: a chain whose label_asym
    differs from its auth id (5S9P-style deposits) still maps through
    its own segments (review round 1, F1)."""
    parsed = parse_mmcif("9ZZY", read_fixture("mini_9ZZY.cif"))
    # label_asym C / auth_asym A: strand "A" segments resolved onto C.
    assert set(parsed.ref_seq_segments) == {"C"}
    chain = parsed.chains["C"]
    assert chain.label_asym == "C" and chain.auth_asym == "A"
    ligand = next(l for l in parsed.ligands if l.comp_id == "LG2")
    contact = compute_chain_contacts(parsed, ligand, chain)
    assert contact.mapped is True
    assert contact.accession == "P12346"
    assert contact.contacts_uniprot == {5: 104, 6: 105}


def test_fully_alt_modelled_ligand_instance_kept():
    """An instance with ONLY alternate-conformer atoms still yields one
    record with its own alt atoms (review round 1, F7); primary-alt
    atoms still win when present. With TWO alternate conformers modelled
    (B: 6 atoms, C: 3 atoms in the fixture), exactly ONE set is kept —
    the sorted-first non-empty alt id, never the non-physical union
    (review round 3, H3)."""
    parsed = parse_mmcif("9ZZY", read_fixture("mini_9ZZY.cif"))
    by_ccd = {lig.comp_id: lig for lig in parsed.ligands}
    assert "ALT" in by_ccd
    alt = by_ccd["ALT"]
    assert alt.heavy_atom_count == 6  # conformer B only; the union is 9
    assert alt.atoms[0] == (95.0, 95.0, 95.0)  # B coordinates, not C
    assert all(x < 100.0 for x, _y, _z in alt.atoms)
    assert by_ccd["LG2"].heavy_atom_count == 6


# --- KAc-Asn detector (decision 6) ---------------------------------------


@pytest.mark.parametrize(
    "sequence, expected",
    [
        ("AAAAYNAA", (5, KAC_ASN_BASIS_HEURISTIC)),  # N at idx 5, frac 0.75
        ("AAYNAAAA", (3, KAC_ASN_BASIS_HEURISTIC)),  # frac 0.5
        ("YNAAAAAA", (None, KAC_ASN_BASIS_UNDETECTED)),  # frac 0.25 outside window
        ("AAYNYNAA", (None, KAC_ASN_BASIS_AMBIGUOUS)),  # fracs 0.5 and 0.75
        ("AAAAAAAA", (None, KAC_ASN_BASIS_UNDETECTED)),
    ],
)
def test_kac_asn_detector(sequence, expected):
    assert locate_kac_asn(sequence) == expected


def test_kac_asn_detector_seeded_cabdf1_domains():
    """The two seeded CaBdf1 domains MUST resolve (review round 1, F3 —
    the primary screen targets must not record yn_window_undetected):
    BD1 Asn at idx 44/112 (frac 0.402), BD2 Asn at 43/112 (frac 0.393).
    Their non-BC-loop YN decoys at fracs 0.21/0.23 stay outside the
    tolerance-widened window."""
    from bromodomain_triage.targets.seed import load_seed

    seed = load_seed()
    domains = {
        d.target_domain_id: d
        for d in seed.records
        if d.accession == "Q5A4W8"
    }
    assert set(domains) == {"Q5A4W8:206-317", "Q5A4W8:383-494"}
    idx, basis = locate_kac_asn(domains["Q5A4W8:206-317"].domain_sequence)
    assert (idx, basis) == (44, KAC_ASN_BASIS_HEURISTIC)
    idx, basis = locate_kac_asn(domains["Q5A4W8:383-494"].domain_sequence)
    assert (idx, basis) == (43, KAC_ASN_BASIS_HEURISTIC)


def test_kac_asn_detector_specificity_kept():
    """Window widening must admit no additional seeded-domain YN decoy
    (F3/H2): every non-BC-loop YN below the bound sits at frac 0.277 or
    less, and the one above at 0.839 — all reproducible from the seed.
    """
    from bromodomain_triage.targets.seed import load_seed

    seed = load_seed()
    domains = {d.target_domain_id: d for d in seed.records}
    # S. cerevisiae Bdf1 BD2 — the only YN sits at frac 0.232 (outside
    # the widened window): detection correctly stays off for this domain.
    idx, basis = locate_kac_asn(domains["P35817:312-423"].domain_sequence)
    assert idx is None and basis == KAC_ASN_BASIS_UNDETECTED
    # PBRM1 BD4 — YN at frac 0.768 (detected) with a second YN at 0.839
    # that stays above the upper bound (no ambiguity).
    idx, basis = locate_kac_asn(domains["Q86U86:516-627"].domain_sequence)
    assert (idx, basis) == (85, KAC_ASN_BASIS_HEURISTIC)
    # BRDT BD2 — the 0.277 decoy (the closest seeded decoy to the 0.30
    # bound, 0.023 below it) stays outside; the true BC-loop YN at 0.768
    # is detected unambiguously.
    idx, basis = locate_kac_asn(domains["Q58F21:267-378"].domain_sequence)
    assert (idx, basis) == (85, KAC_ASN_BASIS_HEURISTIC)


@pytest.mark.parametrize("tyr_index, detected", [
    (27, False),  # frac 0.29 — just below the 0.30 effective bound
    (28, True),   # frac 0.30 — lower bound is INCLUSIVE
    (78, True),   # frac 0.80 — upper bound is INCLUSIVE
    (79, False),  # frac 0.81 — just above the 0.80 effective bound
])
def test_kac_asn_window_bounds_are_locked(tyr_index, detected):
    """Near-boundary lock on the widened window (H2): the effective
    bounds 0.30/0.80 (window 0.35-0.75, tolerance 0.05, inclusive) are
    pinned by synthetic 100-residue sequences so the 0.02 margin above
    the BRDT-BD2 0.277 decoy can never silently erode."""
    seq = ["A"] * 100
    seq[tyr_index:tyr_index + 2] = ["Y", "N"]
    idx, basis = locate_kac_asn("".join(seq))
    if detected:
        assert (idx, basis) == (tyr_index + 1, KAC_ASN_BASIS_HEURISTIC)
    else:
        assert idx is None and basis == KAC_ASN_BASIS_UNDETECTED


# --- RCSB client parsing layer (offline, recorded payloads) --------------


def test_parse_search_response_fixture():
    body = json.loads(read_fixture("search_response.json"))
    assert parse_search_response(body) == ["5QIA", "5R4Z"]


def test_search_zero_match_204_yields_empty():
    """The Search API answers zero-match POSTs with HTTP 204 (empty body),
    which ``_request`` maps to the ``b"{}"`` sentinel; the search helpers
    honour exactly that sentinel as a zero match (review round 1, F8)."""
    def zero_match(url, payload):
        assert payload is not None  # 204 semantics apply to POSTs only
        return b"{}"

    assert rcsb.search_exact_structure("Cc1ccccc1", request=zero_match) == []
    assert rcsb.search_pfam_entries(request=zero_match) == []


def test_search_schema_drift_raises_not_zero_match():
    """A non-empty body LACKING ``result_set`` is schema drift and raises —
    it must be distinguishable from a legitimate 204 zero-match (F8):"""
    def drifted(url, payload):
        return b'{"new_shape": 1}'

    with pytest.raises(RcsbError, match="result_set"):
        rcsb.search_exact_structure("Cc1ccccc1", request=drifted)
    with pytest.raises(RcsbError, match="result_set"):
        rcsb.search_pfam_entries(request=drifted)


def test_parse_search_response_refuses_truncated_page():
    body = {"result_set": [{"identifier": "5R4Z"}], "total_count": 5000}
    with pytest.raises(RcsbError, match="truncate"):
        parse_search_response(body)


def test_parse_ccd_smiles_prefers_canonical():
    smiles = parse_ccd_smiles(read_fixture("ccd_GWX.cif"))
    assert smiles == "COCC(=O)Nc1cccc(NC(C)=O)c1"


def test_parse_ccd_smiles_none_when_undescribed():
    assert parse_ccd_smiles(read_fixture("ccd_no_descriptor.cif")) is None
