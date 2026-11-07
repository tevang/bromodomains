"""One-time deterministic builder for the audited 2026-11-07 public inputs.

The three source paths are required arguments. Runtime readers and tests never
look in the planning ``/tmp`` location; this module performs no network I/O.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Mapping

from bromodomain_triage.chemistry.standardise import standardise_structure
from bromodomain_triage.structures.store import load_cache

from .models import PromiscuityValidationError
from .observations import (
    DATA_USE_TERMS,
    DEFAULT_EXACT_LOOKUP_PATH,
    DEFAULT_OBSERVATION_PATH,
    OBSERVATION_SCHEMA_VERSION,
    RETRIEVAL_DATE,
    TARGET_CLASSES,
    TARGET_TAXONOMY_VERSION,
    expected_non_bromodomain_pairs,
    finalise_observation,
    validate_observations,
    write_observations,
)

# Explicit selection, not a contact-graph inference. In particular the five
# F8 rows preserve the normative prompt class scenario while remaining tied
# to an actual selected RCSB ligand/polymer entity pair and SIFTS alignment.
# (pdb, ccd, nonpolymer entity, polymer entity, UniProt, class, rationale)
_SELECTIONS: dict[str, tuple[str, str, str, str, str, str, str]] = {
    "5S39": ("W0Y", "5S39_2", "5S39_1", "P0DTD1", "viral_non_structural_protein", "Normative Plate 5 F8 prompt assignment; RCSB title/entity identify the SARS-CoV-2 Nsp3 macrodomain in the selected complex."),
    "5S5N": ("W0Y", "5S5N_10", "5S5N_4", "A0A8V0Z8P0", "tubulin_tyrosine_ligase", "Normative Plate 5 F8 prompt assignment selecting the tubulin-tyrosine ligase entity, not the tubulin or stathmin entities."),
    "7G95": ("W0Y", "7G95_3", "7G95_2", "Q92974", "rho_guanine_nucleotide_exchange_factor", "Normative Plate 5 F8 prompt assignment selecting ARHGEF2 rather than RhoA in the deposited complex."),
    "7HMM": ("W0Y", "7HMM_2", "7HMM_1", "Q62191", "e3_ubiquitin_protein_ligase", "Normative Plate 5 F8 prompt assignment from the selected TRIM21 polymer entity."),
    "7IMS": ("W0Y", "7IMS_2", "7IMS_1", "P0DTC9", "viral_nucleoprotein", "Normative Plate 5 F8 prompt assignment from the selected SARS-CoV-2 nucleoprotein entity."),
    "5QIA": ("GWA", "5QIA_4", "5QIA_1", "Q460N5", "parp_macrodomain", "Selected entity metadata identifies human PARP14 macrodomain 3."),
    "5QRT": ("GWA", "5QRT_3", "5QRT_1", "O15178", "t_box_transcription_factor", "Selected entity metadata identifies the Brachyury T-box transcription factor."),
    "5RB0": ("GWA", "5RB0_4", "5RB0_1", "Q7LBC6", "jmjc_histone_demethylase", "Selected entity metadata identifies JMJD1B lysine-specific demethylase 3B."),
    "7H2R": ("GWA", "7H2R_4", "7H2R_2", "Q32ZE1", "viral_serine_protease", "Selected polymer entity 2 is serine protease NS3; the separate NS2B entity is not substituted."),
    "5QJT": ("K24", "5QJT_3", "5QJT_1", "Q9UKK9", "adp_sugar_pyrophosphatase", "Selected entity metadata identifies NUDT5 ADP-sugar pyrophosphatase."),
    "7H3N": ("K24", "7H3N_2", "7H3N_1", "Q65900", "viral_2a_protease", "Selected entity metadata identifies Coxsackievirus protease 2A."),
    "7HKM": ("K24", "7HKM_7", "7HKM_1", "Q91H74", "viral_rna_dependent_rna_polymerase", "Selected entity and title identify Dengue NS5 RNA-dependent RNA polymerase."),
    "7IM4": ("K24", "7IM4_3", "7IM4_1", "P0DTC9", "viral_nucleoprotein", "Selected entity metadata identifies SARS-CoV-2 nucleoprotein; repeated class context is preserved."),
    "5RW0": ("WGD", "5RW0_2", "5RW0_1", "Q96HY7", "oxoglutarate_dehydrogenase_e1", "Selected entity metadata identifies mitochondrial DHTKD1 2-oxoglutarate dehydrogenase E1 component."),
    "7HU1": ("A1BM3", "7HU1_2", "7HU1_1", "Q42561", "acyl_carrier_protein_thioesterase", "Selected entity metadata identifies FatA oleoyl-acyl-carrier-protein thioesterase."),
}


def _read_json(path: str | Path) -> tuple[dict, str]:
    source = Path(path).read_bytes()
    return json.loads(source), hashlib.sha256(source).hexdigest()


def build_observation_records(
    rcsb_metadata_path: str | Path,
    rcsb_identity_path: str | Path,
    ccd_identity_path: str | Path,
    *,
    exact_lookup_path: str | Path = DEFAULT_EXACT_LOOKUP_PATH,
) -> list[dict]:
    metadata, metadata_hash = _read_json(rcsb_metadata_path)
    identity, identity_hash = _read_json(rcsb_identity_path)
    ccd_document, ccd_hash = _read_json(ccd_identity_path)
    metadata_entries = metadata["data"]["entries"]
    identity_entries = identity["data"]["entries"]
    ccd_entries = ccd_document["data"]["chem_comps"]
    if len(metadata_entries) != 15 or len(identity_entries) != 15 or len(ccd_entries) != 5:
        raise PromiscuityValidationError("audited source cardinalities must be 15/15/5")
    metadata_by_id = {str(entry["rcsb_id"]): entry for entry in metadata_entries}
    identity_by_id = {str(entry["rcsb_id"]): entry for entry in identity_entries}
    ccd_by_id = {str(entry["chem_comp"]["id"]): entry for entry in ccd_entries}
    if set(metadata_by_id) != set(_SELECTIONS) or set(identity_by_id) != set(_SELECTIONS):
        raise PromiscuityValidationError("audited entry IDs do not cover exactly the curated occurrences")
    cache = load_cache(exact_lookup_path)
    expected_pairs = expected_non_bromodomain_pairs(exact_lookup_path)
    source_hashes = {
        "rcsb_metadata": metadata_hash,
        "rcsb_identity": identity_hash,
        "ccd_identity": ccd_hash,
    }
    records: list[dict] = []
    for pdb_id in sorted(_SELECTIONS):
        ccd, nonpolymer_id, polymer_id, accession, class_id, rationale = _SELECTIONS[pdb_id]
        entry = metadata_by_id[pdb_id]
        nonpolymers = [e for e in entry["nonpolymer_entities"] if e["rcsb_id"] == nonpolymer_id]
        polymers = [e for e in entry["polymer_entities"] if e["rcsb_id"] == polymer_id]
        if len(nonpolymers) != 1 or len(polymers) != 1:
            raise PromiscuityValidationError(f"{pdb_id}: selected entity is missing or ambiguous")
        nonpolymer = nonpolymers[0]
        polymer = polymers[0]
        if nonpolymer["nonpolymer_comp"]["chem_comp"]["id"] != ccd:
            raise PromiscuityValidationError(f"{pdb_id}: selected ligand CCD mismatch")
        identifiers = polymer["rcsb_polymer_entity_container_identifiers"]
        if identifiers.get("uniprot_ids") != [accession]:
            raise PromiscuityValidationError(f"{pdb_id}: selected entity UniProt mapping is ambiguous")
        align_entities = [e for e in identity_by_id[pdb_id]["polymer_entities"] if e["rcsb_id"] == polymer_id]
        if len(align_entities) != 1:
            raise PromiscuityValidationError(f"{pdb_id}: SIFTS entity mapping is missing or ambiguous")
        alignments = [a for a in align_entities[0]["rcsb_polymer_entity_align"] if a.get("reference_database_accession") == accession]
        if len(alignments) != 1:
            raise PromiscuityValidationError(f"{pdb_id}: accession alignment is missing or ambiguous")
        alignment = alignments[0]
        regions = alignment.get("aligned_regions", [])
        if alignment.get("provenance_source") != "SIFTS" or alignment.get("reference_database_name") != "UniProt" or len(regions) != 1:
            raise PromiscuityValidationError(f"{pdb_id}: exactly one contiguous SIFTS/UniProt region is required")
        region = regions[0]
        if set(region) != {"entity_beg_seq_id", "ref_beg_seq_id", "length"}:
            raise PromiscuityValidationError(f"{pdb_id}: unsupported alignment-region fields")
        entity_begin = int(region["entity_beg_seq_id"])
        ref_begin = int(region["ref_beg_seq_id"])
        length = int(region["length"])
        deposited = polymer["entity_poly"]["pdbx_seq_one_letter_code_can"]
        if min(entity_begin, ref_begin, length) < 1 or entity_begin + length - 1 > len(deposited):
            raise PromiscuityValidationError(f"{pdb_id}: aligned region is outside the deposited sequence")
        sequence = deposited[entity_begin - 1 : entity_begin - 1 + length]
        target_end = ref_begin + length - 1
        candidates = [
            (compound_id, lookup)
            for compound_id, lookup in cache["lookups"].items()
            if any(e["pdb_id"] == pdb_id and e["label"] == "non-bromodomain" for e in lookup["entries"])
        ]
        if len(candidates) != 1:
            raise PromiscuityValidationError(f"{pdb_id}: exact-cache compound selection is ambiguous")
        compound_id, lookup = candidates[0]
        ccd_record = ccd_by_id.get(ccd)
        if ccd_record is None:
            raise PromiscuityValidationError(f"{pdb_id}: missing CCD identity")
        descriptor = ccd_record["rcsb_chem_comp_descriptor"]
        if descriptor["InChIKey"] != compound_id:
            raise PromiscuityValidationError(f"{pdb_id}: CCD/exact-cache compound identity mismatch")
        source_smiles = lookup["smiles"]
        if standardise_structure(source_smiles).inchikey != compound_id:
            raise PromiscuityValidationError(f"{pdb_id}: exact-cache source structure mismatch")
        taxonomy = TARGET_CLASSES[class_id]
        record = {
            "schema_version": OBSERVATION_SCHEMA_VERSION,
            "compound_id": compound_id,
            "source_smiles": source_smiles,
            "pdb_id": pdb_id,
            "ccd": ccd,
            "ccd_name": ccd_record["chem_comp"]["name"],
            "ccd_inchikey": descriptor["InChIKey"],
            "ccd_smiles": descriptor["SMILES"],
            "title": entry["struct"]["title"],
            "nonpolymer_entity_id": nonpolymer_id,
            "polymer_entity_id": polymer_id,
            "nonpolymer_auth_chains": sorted(set(nonpolymer["rcsb_nonpolymer_entity_container_identifiers"]["auth_asym_ids"])),
            "polymer_auth_chains": sorted(set(identifiers["auth_asym_ids"])),
            "polymer_entity_description": polymer["rcsb_polymer_entity"]["pdbx_description"],
            "deposited_entity_sequence": deposited,
            "uniprot_accession": accession,
            "target_start": ref_begin,
            "target_end": target_end,
            "target_domain_id": f"{accession}:{ref_begin}-{target_end}",
            "target_sequence": sequence,
            "alignment_provenance_source": "SIFTS",
            "reference_database_name": "UniProt",
            "entity_beg_seq_id": entity_begin,
            "ref_beg_seq_id": ref_begin,
            "alignment_length": length,
            "taxonomy_version": TARGET_TAXONOMY_VERSION,
            "target_class_id": class_id,
            "target_class_name": taxonomy["name"],
            "unrelated_group_id": taxonomy["group_id"],
            "unrelated_group_name": taxonomy["group_name"],
            "selection_rationale": rationale,
            "selection_basis": "curated prompt class scenario plus selected RCSB complex/entity metadata; no ligand-residue contacts asserted",
            "retrieval_date": RETRIEVAL_DATE,
            "source_fingerprints": source_hashes,
            "data_use_terms": DATA_USE_TERMS,
        }
        records.append(finalise_observation(record))
    errors = validate_observations(records, expected_pairs=expected_pairs)
    if errors:
        raise PromiscuityValidationError("builder produced invalid observations:\n" + "\n".join(errors))
    if len(records) != 15:
        raise PromiscuityValidationError("builder must produce exactly 15 records")
    return records


def build_observation_store(
    rcsb_metadata_path: str | Path,
    rcsb_identity_path: str | Path,
    ccd_identity_path: str | Path,
    *,
    exact_lookup_path: str | Path = DEFAULT_EXACT_LOOKUP_PATH,
    output_path: str | Path = DEFAULT_OBSERVATION_PATH,
) -> list[dict]:
    records = build_observation_records(
        rcsb_metadata_path, rcsb_identity_path, ccd_identity_path,
        exact_lookup_path=exact_lookup_path,
    )
    expected = expected_non_bromodomain_pairs(exact_lookup_path)
    return write_observations(records, output_path, expected_pairs=expected)


__all__ = ["build_observation_records", "build_observation_store"]
