"""Type-separated exports of source evidence and separately generated model inputs.

CSV cells are JSON values, preserving nulls, lists and numeric types. The complete
record accompanies each projection so readers can recover source-specific fields.
"""
from __future__ import annotations

import csv
import json
from collections import defaultdict
from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass
from pathlib import Path

from rdkit import Chem

from bromodomain_triage.orchestration.models import canonical_json, to_jsonable

from .annotations import LigandAnnotation
from .models import SCHEMA_VERSION
from .store import ReactionStore, StoredReaction, require_record_type


def _write_json(path: Path, value: object) -> None:
    path.write_text(canonical_json(value) + "\n", encoding="utf-8")


def _write_table(path: Path, columns: tuple[str, ...], rows: Iterable[dict]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        for row in rows:
            writer.writerow({key: canonical_json(row[key]) for key in columns})


def _licences(records: Iterable[StoredReaction]) -> list[dict]:
    unique = {(r.source, r.source_manifest_digest, r.licence.token, r.licence.terms, r.licence.attribution)
              for r in records}
    return [dict(zip(("source", "source_manifest_digest", "token", "terms", "attribution"), values, strict=True))
            for values in sorted(unique)]


def _ord_fields(fields: dict) -> dict:
    components = [component for name, reaction_input in sorted(fields.get("inputs", {}).items())
                  for component in reaction_input.get("components", ())]
    yields = [{"outcome_index": outcome_index, "product_index": product_index,
               "product_identifiers": product.get("identifiers"), "measurement": measurement}
              for outcome_index, outcome in enumerate(fields.get("outcomes", ()))
              for product_index, product in enumerate(outcome.get("products", ()))
              for measurement in product.get("measurements", ())
              if measurement.get("type") == "YIELD"]
    return {
        "reagents": [c for c in components if c.get("reaction_role") in {"REAGENT", "CATALYST"}] or None,
        "solvent": [c for c in components if c.get("reaction_role") == "SOLVENT"] or None,
        "reported_yield": yields or None,
    }


def _step(record: StoredReaction) -> dict:
    fields = record.source_fields

    def smiles(role: str) -> list[str | None]:
        return [p.parent_smiles for p in record.participants if p.role == role]

    reactants, products = smiles("reactants"), smiles("products")
    if record.record_type == "generated" and ">>" in record.generated_reaction_smiles:
        left, right = record.generated_reaction_smiles.split(">>", 1)
        reactants, products = [left], [right]
    experimental = {
        "reagents": fields.get("reagents"),
        "solvent": fields.get("solvents", fields.get("solvent")),
        "reported_yield": fields.get("reported_yield"),
    }
    if "inputs" in fields or "outcomes" in fields:
        experimental.update(_ord_fields(fields))
    return {
        "record_id": record.record_id, "record_type": record.record_type,
        "reactant_smiles": reactants, "product_smiles": products,
        **experimental, "conditions": fields.get("conditions"),
        "route_id": record.route_id, "route_position": record.route_position,
        "compound_identifiers": {"ligand_inchikey": record.match.ligand_inchikey,
                                 "product_inchikey": record.match.product_inchikey,
                                 "comparison": record.match.comparison},
        "source": record.source, "source_record_id": record.source_record_id,
        "source_location": record.source_location, "licence_token": record.licence.token,
        "attribution": record.licence.attribution, "record": record.to_dict(),
    }


STEP_COLUMNS = ("record_id", "record_type", "reactant_smiles", "product_smiles", "reagents", "solvent",
                "conditions", "reported_yield", "route_id", "route_position", "compound_identifiers", "source",
                "source_record_id", "source_location", "licence_token", "attribution", "record")
ANNOTATION_COLUMNS = tuple(LigandAnnotation.__dataclass_fields__) + ("source", "source_manifest_digest", "licence_token", "attribution")


def export_dataset(store: ReactionStore, record_type: str, annotations: Iterable[LigandAnnotation],
                   directory: str | Path, *, route_metadata: Mapping[str, dict] | None = None) -> dict:
    """Export a single type; annotation rows retain separate domain/taxon evidence."""
    kind = require_record_type(record_type)
    records = store.records(kind)
    annotation_sources = defaultdict(set)
    for r in records:
        annotation_sources[r.match.ligand_inchikey, r.universe_digest].add(
            (r.source, r.source_manifest_digest, r.licence.token, r.licence.attribution))
    rows = tuple(a for a in annotations if (a.ligand_inchikey, a.universe_digest) in annotation_sources)
    if {(a.ligand_inchikey, a.universe_digest) for a in rows} != annotation_sources.keys():
        raise ValueError("annotations are required for every exported ligand and universe")
    if route_metadata is not None:
        for route_id in {r.route_id for r in records}:
            metadata = route_metadata.get(route_id)
            if not isinstance(metadata, Mapping) or any(
                not isinstance(metadata.get(name), (list, tuple)) for name in ("links", "termini", "notes")
            ):
                raise ValueError(f"links, termini and notes are required for route {route_id}")
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    steps = [_step(r) for r in records]
    _write_table(directory / "steps.csv", STEP_COLUMNS, steps)
    groups: dict[str, list[dict]] = defaultdict(list)
    for step in steps:
        groups[step["route_id"]].append(step)
    routes = [{"route_id": route, "record_type": kind,
               **{name: route_metadata[route][name] if route_metadata is not None else None
                  for name in ("links", "termini", "notes")},
               "steps": sorted(group, key=lambda x: (x["route_position"], x["record_id"]))}
              for route, group in sorted(groups.items())]
    _write_json(directory / "routes.json", routes)
    annotation_rows = []
    for annotation in rows:
        sources = annotation_sources[annotation.ligand_inchikey, annotation.universe_digest]
        for source, digest, token, attribution in sorted(sources):
            annotation_rows.append(to_jsonable(annotation) | {"source": source, "source_manifest_digest": digest,
                                                               "licence_token": token, "attribution": attribution})
    _write_table(directory / "annotations.csv", ANNOTATION_COLUMNS, annotation_rows)
    manifest = {"schema_version": SCHEMA_VERSION, "record_type": kind,
                "counts": {"steps": len(steps), "routes": len(routes), "annotation_rows": len(annotation_rows)},
                "files": ["steps.csv", "routes.json", "annotations.csv"], "licences": _licences(records)}
    _write_json(directory / "manifest.json", manifest)
    return manifest


@dataclass(frozen=True)
class GeneratedInput:
    """One generator-produced input line and the template or rule used."""
    line: str
    template: str


def _mapped_atoms(smiles: str) -> tuple[dict[int, tuple[int, int]], int]:
    params = Chem.SmilesParserParams()
    params.sanitize = False
    params.removeHs = False
    params.allowCXSMILES = False
    params.parseName = False
    molecule = Chem.MolFromSmiles(smiles, params)
    if molecule is None or molecule.GetNumAtoms() == 0:
        raise ValueError("invalid mapped SMILES")
    molecule.UpdatePropertyCache(strict=False)
    atoms = {}
    charge = 0
    for atom in molecule.GetAtoms():
        number = atom.GetAtomMapNum()
        if not number or number in atoms:
            raise ValueError("every atom must have a unique positive map number")
        if atom.GetAtomicNum() == 0 or atom.GetTotalNumHs():
            raise ValueError("mapped steps require real elements and explicit mapped hydrogens")
        atoms[number] = (atom.GetAtomicNum(), atom.GetIsotope())
        charge += atom.GetFormalCharge()
    if set(atoms) != set(range(1, len(atoms) + 1)):
        raise ValueError("atom maps must be contiguous from 1 through the atom count")
    return atoms, charge


def _mapped_step_tag(line: str) -> int:
    parts = line.split("|")
    if len(parts) != 2 or not parts[1].isascii() or not parts[1].isdecimal():
        raise ValueError("mapped steps require one integer pathway id")
    sides = parts[0].split(">")
    if len(sides) != 3 or sides[1]:
        raise ValueError("mapped steps require reactants>>products")
    left, right = _mapped_atoms(sides[0]), _mapped_atoms(sides[2])
    if left != right:
        raise ValueError("mapped atoms, isotopes and net charge must agree on both sides")
    return int(parts[1])


def export_model_inputs(store: ReactionStore, record_type: str, directory: str | Path, *,
                        target_format: str, generator_identity: str, generator_version: str,
                        generate: Callable[[StoredReaction], Iterable[GeneratedInput]]) -> dict:
    """Run an explicitly supplied generator; never infer or fabricate elementary steps."""
    kind = require_record_type(record_type)
    if kind == "generated":
        raise ValueError("model generation requires overall reaction records")
    if any(not isinstance(s, str) or not s.strip() for s in (target_format, generator_identity, generator_version)):
        raise ValueError("target format and generator identity and version are required")
    if target_format.strip().casefold() not in {
        "afm", "flower", "afm elementary steps", "flower elementary steps", "afm/flower elementary steps",
    }:
        raise ValueError("target format must identify AFM or FlowER mapped elementary steps")
    records = store.records(kind)
    outputs, failures = [], []
    pathway_ids: set[int] = set()
    for record in records:
        provenance = {"record_id": record.record_id, "universe_digest": record.universe_digest,
                      "source": record.source, "source_record_id": record.source_record_id,
                      "licence_token": record.licence.token, "attribution": record.licence.attribution}
        try:
            result = tuple(generate(record))
            if not result:
                raise ValueError("generator produced no input")
            if any(not isinstance(item, GeneratedInput) or not isinstance(item.line, str)
                   or not item.line.strip() or "\n" in item.line or "\r" in item.line
                   or not isinstance(item.template, str) or not item.template.strip() for item in result):
                raise ValueError("generator output requires single-line input and a template")
            tags = {_mapped_step_tag(item.line) for item in result}
            if tags & pathway_ids:
                raise ValueError("pathway id reused across overall reactions")
        except Exception as exc:
            failures.append({**provenance, "reason": f"{type(exc).__name__}: {exc}"})
            continue
        pathway_ids.update(tags)
        for item in result:
            outputs.append({**provenance, "record_type": "generated",
                            "template": item.template, "line": item.line})
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "model_input.txt").write_text("".join(o["line"] + "\n" for o in outputs), encoding="utf-8")
    _write_json(directory / "model_input_records.json", outputs)
    manifest = {"schema_version": SCHEMA_VERSION, "record_type": kind, "target_format": target_format,
                "generator": {"identity": generator_identity, "version": generator_version},
                "failures": failures, "licences": _licences(records),
                "files": ["model_input.txt", "model_input_records.json"]}
    _write_json(directory / "manifest.json", manifest)
    return manifest
