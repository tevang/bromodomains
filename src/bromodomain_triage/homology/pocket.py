"""Fresh experimental ALY pocket measurement and validated loop evidence."""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Callable, Iterable, Mapping

import gemmi
from bromodomain_triage.targets.model import DomainTarget
from bromodomain_triage.targets.seed import load_seed
from bromodomain_triage.structures.mmcif import ParsedEntry, RefSeqSegment, parse_mmcif

from .artefacts import POCKET_RULE_VERSION, sha256_text, validate_reference_manifest, write_json
from .errors import ReferenceValidationError

POCKET_CUTOFF_A = 5.0
CANONICAL_TOPOLOGY_CITATION = (
    "Dhalluin et al., Nature 399:491-496 (1999), doi:10.1038/20974; "
    "ZA=inter-alpha_Z/alpha_A and BC=inter-alpha_B/alpha_C topology"
)
AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


@dataclass(frozen=True)
class LoopBoundary:
    name: str
    start_label_seq: int
    end_label_seq: int
    evidence: str

    def to_dict(self) -> dict:
        return {
            "start_label_seq": self.start_label_seq,
            "end_label_seq": self.end_label_seq,
            "evidence": self.evidence,
        }


@dataclass(frozen=True)
class Helix:
    helix_id: str
    start_label_seq: int
    end_label_seq: int
    helix_class: str


def _cell(row: list[str | None], tags: dict[str, int], name: str) -> str:
    if name not in tags:
        return ""
    value = row[tags[name]]
    return "" if value in (None, "?", ".") else str(value)


def _helices(mmcif_text: str, chain_label: str) -> list[Helix]:
    block = gemmi.cif.read_string(mmcif_text).sole_block()
    table = block.find_mmcif_category("_struct_conf.")
    tags = {tag.split(".")[1]: i for i, tag in enumerate(table.tags)}
    helices = []
    for row in table:
        if _cell(row, tags, "conf_type_id") != "HELX_P":
            continue
        if _cell(row, tags, "beg_label_asym_id") != chain_label:
            continue
        if _cell(row, tags, "end_label_asym_id") != chain_label:
            raise ReferenceValidationError(f"{chain_label}: helix crosses label chains")
        try:
            helices.append(Helix(
                helix_id=_cell(row, tags, "id"),
                start_label_seq=int(_cell(row, tags, "beg_label_seq_id")),
                end_label_seq=int(_cell(row, tags, "end_label_seq_id")),
                helix_class=_cell(row, tags, "pdbx_PDB_helix_class"),
            ))
        except ValueError as exc:
            raise ReferenceValidationError(f"{chain_label}: malformed/non-numeric helix boundary") from exc
    return sorted(helices, key=lambda h: (h.start_label_seq, h.end_label_seq, h.helix_id))


def _uniprot_segments(entry: ParsedEntry, chain_label: str, target: DomainTarget) -> list[RefSeqSegment]:
    segments = entry.ref_seq_segments.get(chain_label, [])
    if not segments:
        raise ReferenceValidationError(f"{entry.pdb_id}/{chain_label}: no UniProt mapping")
    if any(segment.has_insertion for segment in segments):
        raise ReferenceValidationError(f"{entry.pdb_id}/{chain_label}: insertion-coded UniProt mapping")
    if {segment.accession for segment in segments} != {target.accession}:
        raise ReferenceValidationError(
            f"{entry.pdb_id}/{chain_label}: UniProt mapping disagrees with curated {target.accession}"
        )
    return segments


def label_to_uniprot(
    entry: ParsedEntry, chain_label: str, label_seq: int, target: DomainTarget
) -> int:
    matches = [
        segment.db_begin + label_seq - segment.label_begin
        for segment in _uniprot_segments(entry, chain_label, target)
        if segment.label_begin <= label_seq <= segment.label_end
    ]
    if len(matches) != 1:
        raise ReferenceValidationError(
            f"{entry.pdb_id}/{chain_label}/{label_seq}: expected one UniProt mapping, got {len(matches)}"
        )
    position = matches[0]
    if not target.start <= position <= target.end:
        raise ReferenceValidationError(
            f"{entry.pdb_id}/{chain_label}/{label_seq}: mapped UniProt {position} is outside "
            f"curated {target.target_domain_id}"
        )
    return position


def uniprot_to_label(
    entry: ParsedEntry, chain_label: str, position: int, target: DomainTarget
) -> int:
    matches = [
        segment.label_begin + position - segment.db_begin
        for segment in _uniprot_segments(entry, chain_label, target)
        if segment.db_begin <= position <= segment.db_end
    ]
    if len(matches) != 1:
        raise ReferenceValidationError(
            f"{entry.pdb_id}/{chain_label}: KAc Asn UniProt {position} has {len(matches)} label mappings"
        )
    return matches[0]


def _assert_residue_identity(target: DomainTarget, position: int, comp_id: str, context: str) -> None:
    observed = AA3_TO_1.get(comp_id.upper())
    if observed is None:
        raise ReferenceValidationError(f"{context}: nonstandard/unknown residue {comp_id!r}")
    expected = target.domain_sequence[position - target.start]
    if observed != expected:
        raise ReferenceValidationError(
            f"{context}: coordinate {comp_id}/{observed} contradicts curated sequence "
            f"{expected} at {target.accession}:{position}"
        )


def derive_audited_loops(
    mmcif_text: str,
    entry: ParsedEntry,
    chain_label: str,
    target: DomainTarget,
    kac_asn_uniprot: int,
) -> dict[str, LoopBoundary]:
    """Derive exact loop intervals from deposited helices and KAc-Asn anchor.

    The alpha_B helix must end at the curated-sequence-validated KAc Asn.
    Adjacent class-1 helices identify alpha_C; the preceding class-1
    helix identifies alpha_A and the nearest preceding longer helix alpha_Z. Any
    ambiguity stops reference selection instead of assigning loop numbers.
    """
    helices = [h for h in _helices(mmcif_text, chain_label) if h.helix_class == "1"]
    if len(helices) < 4:
        raise ReferenceValidationError(
            f"{entry.pdb_id}/{chain_label}: fewer than four class-1 helices; cannot audit ZA/BC"
        )
    anchor_label = uniprot_to_label(entry, chain_label, kac_asn_uniprot, target)
    if anchor_label not in entry.chains[chain_label].residues:
        raise ReferenceValidationError(f"{entry.pdb_id}/{chain_label}: KAc Asn coordinates absent")
    comp = entry.chains[chain_label].residues[anchor_label][0]
    _assert_residue_identity(target, kac_asn_uniprot, comp, f"{entry.pdb_id}/{chain_label} KAc Asn")
    alpha_b_matches = [h for h in helices if h.end_label_seq == anchor_label]
    if len(alpha_b_matches) != 1:
        raise ReferenceValidationError(
            f"{entry.pdb_id}/{chain_label}: expected exactly one class-1 alpha_B helix ending at "
            f"KAc Asn label {anchor_label}, observed {[h.helix_id for h in alpha_b_matches]}"
        )
    alpha_b = alpha_b_matches[0]
    b_index = helices.index(alpha_b)
    if b_index < 2 or b_index + 1 >= len(helices):
        raise ReferenceValidationError(f"{entry.pdb_id}/{chain_label}: incomplete helix topology")
    alpha_c = helices[b_index + 1]
    alpha_a = helices[b_index - 1]
    alpha_a_length = alpha_a.end_label_seq - alpha_a.start_label_seq + 1
    alpha_z_candidates = [
        h for h in helices[:b_index - 1]
        if h.end_label_seq < alpha_a.start_label_seq
        and h.end_label_seq - h.start_label_seq + 1 > alpha_a_length
    ]
    if not alpha_z_candidates:
        raise ReferenceValidationError(
            f"{entry.pdb_id}/{chain_label}: no preceding longer alpha_Z helix for alpha_A "
            f"{alpha_a.helix_id}; refusing to guess ZA boundaries"
        )
    alpha_z = alpha_z_candidates[-1]
    if not (alpha_z.end_label_seq < alpha_a.start_label_seq <= alpha_a.end_label_seq < alpha_b.start_label_seq
            and alpha_b.end_label_seq < alpha_c.start_label_seq):
        raise ReferenceValidationError(f"{entry.pdb_id}/{chain_label}: overlapping/incoherent helix topology")
    topology = (
        f"PDB {entry.pdb_id} _struct_conf: alpha_Z={alpha_z.helix_id}[{alpha_z.start_label_seq}-"
        f"{alpha_z.end_label_seq}], alpha_A={alpha_a.helix_id}[{alpha_a.start_label_seq}-"
        f"{alpha_a.end_label_seq}], alpha_B={alpha_b.helix_id}[{alpha_b.start_label_seq}-"
        f"{alpha_b.end_label_seq}], alpha_C={alpha_c.helix_id}[{alpha_c.start_label_seq}-"
        f"{alpha_c.end_label_seq}]; {CANONICAL_TOPOLOGY_CITATION}"
    )
    za = LoopBoundary("ZA", alpha_z.end_label_seq + 1, alpha_a.start_label_seq - 1, topology)
    bc = LoopBoundary("BC", alpha_b.end_label_seq + 1, alpha_c.start_label_seq - 1, topology)
    if za.start_label_seq > za.end_label_seq or bc.start_label_seq > bc.end_label_seq:
        raise ReferenceValidationError(f"{entry.pdb_id}/{chain_label}: empty annotated loop interval")
    return {"ZA": za, "BC": bc}


def measure_reference_pocket(
    entry: ParsedEntry,
    mmcif_text: str,
    *,
    target: DomainTarget,
    chain_label: str,
    ligand_instance: str,
    loops: Mapping[str, LoopBoundary],
    provenance: Mapping[str, object],
    selection_rule: str,
    legacy_4_5_contacts: Iterable[int] = (),
) -> dict:
    """Measure a new 5.0 A heavy-atom pocket; never consume 4.5 A geometry."""
    if chain_label not in entry.chains:
        raise ReferenceValidationError(f"{entry.pdb_id}: chain {chain_label!r} is absent")
    chain = entry.chains[chain_label]
    matching_ligands = [lig for lig in entry.ligands if lig.instance_id == ligand_instance]
    if len(matching_ligands) != 1 or matching_ligands[0].comp_id != "ALY":
        raise ReferenceValidationError(
            f"{entry.pdb_id}: expected one ALY ligand instance {ligand_instance!r}"
        )
    ligand = matching_ligands[0]
    if not ligand.atoms or not all(math.isfinite(v) for xyz in ligand.atoms for v in xyz):
        raise ReferenceValidationError(f"{entry.pdb_id}/{ligand_instance}: ALY heavy coordinates absent/non-finite")
    if set(loops) != {"ZA", "BC"}:
        raise ReferenceValidationError("both audited ZA and BC loops are required")
    selected_labels = set()
    minima: dict[int, float] = {}
    for label_seq, (comp_id, atoms) in chain.residues.items():
        finite_atoms = [xyz for xyz in atoms if len(xyz) == 3 and all(math.isfinite(v) for v in xyz)]
        if len(finite_atoms) != len(atoms):
            raise ReferenceValidationError(f"{entry.pdb_id}/{chain_label}/{label_seq}: non-finite coordinates")
        if not finite_atoms:
            continue
        minimum = min(math.dist(xyz, ligand_xyz) for xyz in finite_atoms for ligand_xyz in ligand.atoms)
        if minimum <= POCKET_CUTOFF_A:
            selected_labels.add(label_seq)
        minima[label_seq] = minimum
    for loop in loops.values():
        if loop.start_label_seq < 1 or loop.start_label_seq > loop.end_label_seq:
            raise ReferenceValidationError(f"{loop.name}: invalid loop interval")
        for label_seq in range(loop.start_label_seq, loop.end_label_seq + 1):
            if label_seq not in chain.residues or not chain.residues[label_seq][1]:
                raise ReferenceValidationError(
                    f"{entry.pdb_id}/{chain_label}: {loop.name} residue {label_seq} has no usable coordinates"
                )
            selected_labels.add(label_seq)
    residues = []
    for label_seq in sorted(selected_labels):
        position = label_to_uniprot(entry, chain_label, label_seq, target)
        comp_id = chain.residues[label_seq][0]
        _assert_residue_identity(target, position, comp_id, f"{entry.pdb_id}/{chain_label}/{label_seq}")
        membership = {
            "kac_5A": minima[label_seq] <= POCKET_CUTOFF_A,
            "ZA": loops["ZA"].start_label_seq <= label_seq <= loops["ZA"].end_label_seq,
            "BC": loops["BC"].start_label_seq <= label_seq <= loops["BC"].end_label_seq,
        }
        residues.append({
            "reference_label_seq": label_seq,
            "reference_uniprot": position,
            "residue_name": comp_id,
            "membership": membership,
            "kac_5A": membership["kac_5A"],
            "minimum_distance_angstrom": minima[label_seq],
        })
    if not any(residue["kac_5A"] for residue in residues):
        raise ReferenceValidationError(f"{entry.pdb_id}/{ligand_instance}: empty fresh 5.0 A contact set")
    required_source = {
        "coordinate_sha256", "source_url", "licence", "provider", "model_type",
    }
    if not required_source <= set(provenance):
        raise ReferenceValidationError(
            f"reference coordinate provenance missing {sorted(required_source - set(provenance))}"
        )
    actual_hash = sha256_text(mmcif_text)
    if provenance["coordinate_sha256"] != actual_hash:
        raise ReferenceValidationError("reference coordinate hash does not match supplied mmCIF bytes")
    manifest = {
        "schema_version": 1,
        "rule_version": POCKET_RULE_VERSION,
        "cutoff_angstrom": POCKET_CUTOFF_A,
        "source": {
            "pdb_id": entry.pdb_id,
            "chain_label": chain_label,
            "chain_auth": chain.auth_asym,
            "model": 1,
            "ligand_instance": ligand_instance,
            "ligand_comp_id": "ALY",
            "coordinate_sha256": actual_hash,
            "source_url": provenance["source_url"],
            "licence": provenance["licence"],
            "provider": provenance["provider"],
            "model_type": provenance["model_type"],
            "retrieval_operation": provenance.get("operation", "unknown"),
            "selection_rule": selection_rule,
            "legacy_4_5_contact_uniprot": sorted(set(legacy_4_5_contacts)),
            "legacy_contacts_used_for_geometry": False,
        },
        "target_domain": {
            "target_domain_id": target.target_domain_id,
            "accession": target.accession,
            "start": target.start,
            "end": target.end,
            "domain_sequence": target.domain_sequence,
        },
        "uniprot_mapping": {
            "method": "PDB_mmCIF__struct_ref_seq_label_seq_to_UniProt",
            "evidence": [
                {
                    "label_begin": segment.label_begin,
                    "label_end": segment.label_end,
                    "db_begin": segment.db_begin,
                    "db_end": segment.db_end,
                    "accession": segment.accession,
                }
                for segment in sorted(
                    _uniprot_segments(entry, chain_label, target),
                    key=lambda s: (s.label_begin, s.db_begin, s.accession),
                )
            ],
        },
        "loop_boundaries": {name: loops[name].to_dict() for name in ("ZA", "BC")},
        "residues": residues,
    }
    validate_reference_manifest(manifest)
    return manifest


def candidate_sort_key(record: Mapping[str, object]) -> tuple:
    # Design decision 2 explicitly evaluates 4QSP first. Other candidates
    # have stable identifiers; no score/outcome enters reference selection.
    return (
        0 if record["pdb_id"] == "4QSP" else 1,
        str(record["pdb_id"]),
        str(record["domain_chain_label"]),
        str(record["ligand_instance"]),
    )


def select_experimental_reference(
    records: Iterable[Mapping[str, object]],
    *,
    targets: Iterable[DomainTarget] | None = None,
    mmcif_loader: Callable[[str], tuple[str, Mapping[str, object]]],
) -> dict:
    """Return the first fully validated candidate or halt with exact evidence."""
    targets = list(targets if targets is not None else load_seed().records)
    by_id = {target.target_domain_id: target for target in targets}
    candidates = sorted(
        (
            record for record in records
            if record.get("retained") is True
            and record.get("ccd") == "ALY"
            and record.get("target_domain_id") in by_id
            and record.get("domain_chain_label")
            and record.get("kac_asn_position")
        ),
        key=candidate_sort_key,
    )
    if not candidates:
        raise ReferenceValidationError("no committed, domain-mapped ALY candidates survive discovery")
    failures = []
    for record in candidates:
        context = f"{record['pdb_id']}/{record['domain_chain_label']}/{record['ligand_instance']}"
        try:
            mmcif_text, provenance = mmcif_loader(str(record["pdb_id"]))
            entry = parse_mmcif(str(record["pdb_id"]), mmcif_text)
            target = by_id[str(record["target_domain_id"])]
            loops = derive_audited_loops(
                mmcif_text, entry, str(record["domain_chain_label"]), target,
                int(record["kac_asn_position"]),
            )
            return measure_reference_pocket(
                entry, mmcif_text,
                target=target,
                chain_label=str(record["domain_chain_label"]),
                ligand_instance=str(record["ligand_instance"]),
                loops=loops,
                provenance=provenance,
                selection_rule="first valid in 4QSP-priority then stable PDB/chain/ALY-instance order",
                legacy_4_5_contacts=record.get("contact_residues") or (),
            )
        except Exception as exc:
            failures.append(f"{context}: {type(exc).__name__}: {exc}")
    raise ReferenceValidationError(
        "no scientifically usable experimental ALY reference; production halted:\n- "
        + "\n- ".join(failures)
    )


def write_reference_manifest(manifest: dict, path: str = "data/homology/reference_manifest.json") -> None:
    write_json(path, manifest, validate_reference_manifest)
