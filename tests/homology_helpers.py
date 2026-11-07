"""Synthetic homology fixtures. Never imported by production artefact builders."""

from __future__ import annotations

from bromodomain_triage.homology.artefacts import (
    FAMILY_ALIGNMENT_RULE_VERSION,
    POCKET_RULE_VERSION,
    PROJECTION_RULE_VERSION,
    SEQUENCE_RULE_VERSION,
    STRUCTURE_RULE_VERSION,
    TRANSFER_RULE_VERSION,
    UNCALIBRATED_REASON,
    WHOLE_DOMAIN_RULE_VERSION,
    content_hash,
)


def family_document():
    return {
        "schema_version": 1,
        "rule_version": FAMILY_ALIGNMENT_RULE_VERSION,
        "algorithm": "FAMSA",
        "package_versions": {"biopython": "1.85", "pyfamsa": "0.5.2"},
        "input_sequence_sha256": "a" * 64,
        "target_count": 1,
        "human_reference_count": 1,
        "fungal_target_count": 0,
        "alignment_length": 2,
        "sequences": [{
            "target_domain_id": "P12345:1-2", "accession": "P12345", "start": 1, "end": 2,
            "organism": "Test", "domain_sequence": "AN", "aligned_sequence": "AN",
            "residue_numbers": [1, 2],
        }],
    }


def manifest_document():
    return {
        "schema_version": 1,
        "rule_version": POCKET_RULE_VERSION,
        "cutoff_angstrom": 5.0,
        "source": {
            "pdb_id": "4QSP", "chain_label": "A", "chain_auth": "A", "model": 1,
            "ligand_instance": "B/ALY", "ligand_comp_id": "ALY",
            "coordinate_sha256": "b" * 64, "source_url": "https://files.rcsb.org/download/4QSP.cif",
            "licence": "CC0-1.0", "selection_rule": "test",
        },
        "target_domain": {
            "target_domain_id": "P12345:1-2", "accession": "P12345", "start": 1, "end": 2,
            "domain_sequence": "AN",
        },
        "uniprot_mapping": {"method": "struct_ref_seq", "evidence": "test"},
        "loop_boundaries": {
            "ZA": {"start_label_seq": 1, "end_label_seq": 1, "evidence": "synthetic explicit ZA interval"},
            "BC": {"start_label_seq": 2, "end_label_seq": 2, "evidence": "synthetic explicit BC interval"},
        },
        "residues": [{
            "reference_label_seq": 1, "reference_uniprot": 1, "residue_name": "ALA",
            "membership": {"kac_5A": True, "ZA": False, "BC": False},
            "kac_5A": True, "minimum_distance_angstrom": 4.9,
        }],
    }


def projection_document():
    return {
        "schema_version": 1,
        "rule_version": PROJECTION_RULE_VERSION,
        "family_alignment_sha256": "c" * 64,
        "reference_manifest_sha256": "d" * 64,
        "reference_target_domain_id": "P12345:1-2",
        "reference_pocket_size": 1,
        "projections": [{
            "target_domain_id": "P12345:1-2", "accession": "P12345", "start": 1, "end": 2,
            "domain_sequence": "AN", "mapping_coverage": 1.0, "mapped_count": 1,
            "mappings": [{
                "reference_column": 1, "reference_label_seq": 1, "reference_uniprot": 1,
                "reference_residue_name": "ALA", "membership": {"kac_5A": True, "ZA": False, "BC": False},
                "target_residue_name": "ALA", "target_uniprot": 1, "target_domain_position": 1,
                "target_label_seq": 1, "mapping_method": "msa", "status": "conserved", "reason": None,
            }],
        }],
    }


def transfer_document():
    document = {
        "schema_version": 1,
        "record_hash": "",
        "transfer_rule_version": TRANSFER_RULE_VERSION,
        "sequence_rule_version": SEQUENCE_RULE_VERSION,
        "structure_rule_version": STRUCTURE_RULE_VERSION,
        "whole_domain_rule_version": WHOLE_DOMAIN_RULE_VERSION,
        "family_alignment_rule_version": FAMILY_ALIGNMENT_RULE_VERSION,
        "source_target": {
            "target_domain_id": "P12345:1-2", "accession": "P12345", "start": 1, "end": 2,
            "domain_sequence": "AN",
        },
        "claimed_target": {
            "target_domain_id": "Q12345:3-4", "accession": "Q12345", "start": 3, "end": 4,
            "domain_sequence": "AN",
        },
        "sequence": {
            "identity_I_seq": 1.0, "coverage_c_seq": 1.0, "component_S_seq": 1.0,
            "reference_count_R": 1, "comparable_count_C": 1, "match_count": 1,
        },
        "structure": {
            "status": "ok", "structure_unavailable_reason": None,
            "rmsd_backbone_angstrom": 0.0, "rmsd_sidechain_angstrom": 0.0,
            "coordinate_coverage_bb": 1.0, "coordinate_coverage_sc": 1.0,
            "component_S_bb": 1.0, "component_S_sc": 1.0, "component_S_struct": 1.0,
            "common_backbone_pairs": 4, "common_sidechain_pairs": 3,
            "expected_source_sidechain_atoms": 3, "expected_target_sidechain_atoms": 3,
        },
        "transfer_similarity": 1.0,
        "transfer_distance": 0.0,
        "whole_domain_context": {"source_reported": None, "computed": {}},
        "differences": [],
        "difference_count": 0,
        "coordinate_provenance": {
            "source": {"coordinate_sha256": "e" * 64, "model_type": "experimental", "provider": "RCSB", "source_url": "https://rcsb.org", "licence": "CC0"},
            "target": {"coordinate_sha256": "f" * 64, "model_type": "experimental", "provider": "RCSB", "source_url": "https://rcsb.org", "licence": "CC0"},
        },
        "pocket_projection": {
            "rule_version": PROJECTION_RULE_VERSION,
            "family_alignment_sha256": "c" * 64,
            "reference_manifest_sha256": "d" * 64,
            "reference_target_domain_id": "P12345:1-2",
            "source_projection_sha256": "0" * 64,
            "claimed_projection_sha256": "1" * 64,
        },
        "calibration_id": None,
        "confidence_value": None,
        "confidence_reason": UNCALIBRATED_REASON,
        "confidence_scale": None,
    }
    document["record_hash"] = content_hash(document)
    return document
