"""Build the offline review catalog from the verified reaction publication."""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict, deque
import csv
from dataclasses import dataclass
from functools import cache
from hashlib import sha256
import json
from pathlib import Path

from rdkit import Chem, rdBase
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D


GRADES = ("Good", "Medium", "Poor")
REASONS = {
    "reviewed_procedure": "Reviewed compound-specific primary procedure with conditions and a reported yield",
    "scheme_only": "Primary source scheme without a full compound-specific procedure",
    "unreviewed_procedure": "Overall reaction from a corpus without compound-specific primary review",
    "conditions_missing": "Experimental conditions absent from the source record",
    "yield_missing": "Reported yield absent from the source record",
    "reactants_missing": "No interpretable source reactant structure",
    "products_missing": "No interpretable source product structure",
    "structure_unresolved": "At least one source reactant or product is missing or unparseable",
    "no_new_product": "All supplied product structures already occur among the supplied inputs",
    "product_elements_missing": "A product contains heavy elements absent from the structured inputs",
    "mapping_conflict": "Source atom maps are duplicated or mismatch a product atom’s mapped precursor",
}
QUALITY_VERSION = "overall-evidence-v1"
AFM_STATUS = "Overall reaction only. No validated mapped elementary-step targets."
SOURCE_LABELS = {"uspto": "Lowe USPTO", "ord": "Open Reaction Database",
                 "acs_figshare": "ACS Supporting Information", "europe_pmc": "Europe PMC"}


def read_json(path: Path):
    return json.loads(path.read_bytes())


def write_json(path: Path, data) -> None:
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def write_js(path: Path, name: str, data) -> None:
    payload = json.dumps(data, ensure_ascii=True, separators=(",", ":"), allow_nan=False)
    path.write_text(f"{name} = {payload};\n", encoding="utf-8")


def export_csv(path: Path, rows: list[dict]) -> None:
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


@dataclass
class Structure:
    smiles: str
    mol: Chem.Mol
    elements: frozenset[int]
    mapped_atoms: tuple[tuple[int, int, int], ...]
    heavy_atom_count: int
    mapped_heavy_atom_count: int


@cache
def parse_structure(text: str, kind: str) -> Structure | None:
    params = Chem.SmilesParserParams()
    params.removeHs = False
    params.parseName = False
    if kind == "INCHI":
        mol = Chem.MolFromInchi(text, removeHs=False)
    elif kind == "MOLBLOCK":
        mol = Chem.MolFromMolBlock(text, removeHs=False)
    elif kind == "SMILES":
        # Reaction SMILES can wrap the fragments of one salt in parentheses.
        if text.startswith("(") and text.endswith(")"):
            text = text[1:-1]
        mol = Chem.MolFromSmiles(text, params)
    else:
        return None
    if not mol or not mol.GetNumAtoms() or any(atom.GetAtomicNum() == 0 for atom in mol.GetAtoms()):
        return None
    maps = []
    elements = set()
    heavy_atoms = mapped_heavy_atoms = 0
    for atom in mol.GetAtoms():
        number = atom.GetAtomicNum()
        index = atom.GetAtomMapNum()
        if index:
            maps.append((index, number, atom.GetIsotope()))
        if number > 1:
            elements.add(number)
            heavy_atoms += 1
            mapped_heavy_atoms += bool(index)
        atom.SetAtomMapNum(0)
    # Keep stereochemistry and source fragments. CX coordinates are recalculated for the drawing.
    flags = (Chem.CXSmilesFields.CX_ENHANCEDSTEREO | Chem.CXSmilesFields.CX_RADICALS
             | Chem.CXSmilesFields.CX_COORDINATE_BONDS | Chem.CXSmilesFields.CX_BOND_ATROPISOMER)
    canonical = Chem.MolToCXSmiles(mol, Chem.SmilesWriteParams(), flags)
    return Structure(canonical, mol, frozenset(elements), tuple(maps), heavy_atoms, mapped_heavy_atoms)


class Drawings:
    def __init__(self, path: Path):
        self.path = path
        self.path.mkdir()
        self.ids: dict[str, int] = {}
        self.failures: set[str] = set()

    def register(self, structure: Structure | None) -> int | None:
        if structure is None or structure.smiles in self.failures:
            return None
        smiles = structure.smiles
        if smiles not in self.ids:
            mol = Chem.Mol(structure.mol)
            mol.RemoveAllConformers()
            number = len(self.ids)
            try:
                rdDepictor.Compute2DCoords(mol)
                drawer = rdMolDraw2D.MolDraw2DSVG(370, 238)
                options = drawer.drawOptions()
                options.clearBackground = False
                options.bondLineWidth = 2.0
                options.padding = 0.1
                drawer.DrawMolecule(mol)
                drawer.FinishDrawing()
            except (ValueError, RuntimeError):
                self.failures.add(smiles)
                return None
            (self.path / f"{number}.svg").write_text(drawer.GetDrawingText(), encoding="utf-8")
            self.ids[smiles] = number
        return self.ids[smiles]


def map_status(inputs: list[Structure], products: list[Structure]) -> str:
    left = [atom for mol in inputs for atom in mol.mapped_atoms]
    right = [atom for mol in products for atom in mol.mapped_atoms]
    if not (left or right):
        return "absent"
    left_by_map = {index: (element, isotope) for index, element, isotope in left}
    right_by_map = {index: (element, isotope) for index, element, isotope in right}
    if len(left_by_map) != len(left) or len(right_by_map) != len(right):
        return "conflicting"
    if left and any(left_by_map.get(index) != atom for index, atom in right_by_map.items()):
        return "conflicting"
    if not (left and right) or any(
        mol.mapped_heavy_atom_count != mol.heavy_atom_count for mol in products
    ):
        return "partial"
    return "product_heavy_atoms_linked"


def curated_fields(record: dict) -> dict:
    fields = record["source_fields"]
    result = {
        "conditions": fields.get("conditions"),
        "reagents": fields.get("reagents"),
        "solvents": fields.get("solvents", fields.get("solvent")),
        "reported_yield": fields.get("reported_yield"),
        "stoichiometry": fields.get("stoichiometry"),
    }
    if record["source"] == "ord":
        components = [c for source_input in fields.get("inputs", {}).values()
                      for c in source_input.get("components", ())]
        def identifiers(component):
            return [item["value"] for item in component.get("identifiers", ())
                    if item.get("type") in {"NAME", "SMILES", "INCHI"} and item.get("value")]
        result["reagents"] = [identifiers(c) for c in components
                              if c.get("reaction_role") in {"REAGENT", "CATALYST"}] or None
        result["solvents"] = [identifiers(c) for c in components if c.get("reaction_role") == "SOLVENT"] or None
        result["reported_yield"] = [
            {"product_identifiers": identifiers(product), "measurement": measurement}
            for outcome in fields.get("outcomes", ())
            for product in outcome.get("products", ())
            for measurement in product.get("measurements", ()) if measurement.get("type") == "YIELD"
        ] or None
    return result


def assess(record: dict, drawings: Drawings) -> dict:
    roles = {"reactants": [], "products": [], "agents": []}
    supplied = {role: [] for role in roles}
    unresolved = 0
    for part in record["participants"]:
        role = part["role"]
        source = part["source_structure"]
        structure = parse_structure(source, part["structure_format"]) if source else None
        if role in {"reactants", "products"} and structure is None:
            unresolved += 1
        workup = any(location.startswith("workups[") for location in part["source_locations"])
        if structure and not workup:
            supplied[role].append(structure)
        drawn = structure
        if drawn is None and part["parent_smiles"]:
            drawn = parse_structure(part["parent_smiles"], "SMILES")
        roles[role].append({
            "drawing": drawings.register(drawn), "smiles": drawn.smiles if drawn else None,
            "inchikey": part["inchikey"], "source": source, "format": part["structure_format"],
            "fallback": drawn is not None and structure is None,
            "source_role": "WORKUP" if workup else part["source_role"],
            "locations": part["source_locations"], "position": len(roles[role]),
        })
    reactants, products = supplied["reactants"], supplied["products"]
    inputs = reactants + supplied["agents"]
    input_smiles = {item.smiles for item in inputs}
    product_elements = set().union(*(item.elements for item in products))
    input_elements = set().union(*(item.elements for item in inputs))
    missing = product_elements - input_elements
    missing_elements = [Chem.GetPeriodicTable().GetElementSymbol(n) for n in sorted(missing)]
    mapping = map_status(inputs, products)
    issues = []
    if not reactants:
        issues.append("reactants_missing")
    if not products:
        issues.append("products_missing")
    if unresolved:
        issues.append("structure_unresolved")
    if inputs and products and all(product.smiles in input_smiles for product in products):
        issues.append("no_new_product")
    if inputs and missing_elements:
        issues.append("product_elements_missing")
    if mapping == "conflicting":
        issues.append("mapping_conflict")
    fields = curated_fields(record)
    experimental = record["record_type"] == "reported" and record["evidence_kind"] == "experimental_procedure"
    if issues:
        grade = "Poor"
    elif experimental and fields["conditions"] and fields["reported_yield"]:
        grade = "Good"
    else:
        grade = "Medium"

    reasons = list(issues)
    if experimental and fields["conditions"] and fields["reported_yield"]:
        reasons.append("reviewed_procedure")
    elif not experimental:
        reasons.append("scheme_only" if record["record_type"] == "reported" else "unreviewed_procedure")
    if not fields["conditions"]:
        reasons.append("conditions_missing")
    if not fields["reported_yield"]:
        reasons.append("yield_missing")

    # Record the canonical structure signature for duplicate review, not for split clearance.
    signature = None
    if products and reactants and not unresolved:
        signatures = [sorted(mol.smiles for mol in members) for members in (reactants, supplied["agents"], products)]
        signature = sha256(json.dumps(signatures, separators=(",", ":")).encode()).hexdigest()

    return {
        "grade": grade, "reasons": reasons, "missing_elements": missing_elements, "mapping": mapping,
        "type": record["record_type"], "source": record["source"], "source_id": record["source_record_id"],
        "id": record["standardized_record_id"], "location": record["source_location"],
        "origin": record["source_origin"], "licence": record["licence"], "publication": record["publication_id"],
        "year": record["year"], "source_manifest_digest": record["source_manifest_digest"],
        "evidence": record["evidence_kind"], "fields": fields, "roles": roles, "signature": signature,
        "input_smiles": sorted(input_smiles), "overlap": set(), "routes": [],
    }


def store_records(records: Path, kind: str, manifest: dict):
    for shard in manifest["shards"]:
        if shard["record_type"] != kind:
            continue
        with (records / "store" / kind / f"{shard['sha256']}.jsonl").open(encoding="utf-8") as handle:
            for line in handle:
                yield json.loads(line)


def binding_labels(records: Path, manifest: dict) -> dict:
    result = defaultdict(lambda: {"name": None, "targets": set()})
    for item in manifest["additional_coverage"].get("probe_identity_receipt", []):
        if not isinstance(item, dict):
            continue
        for match in item.get("public_identities", []):
            result[match["InChIKey"]]["name"] = item["probe"]
    for kind in ("text_mined", "reported"):
        path = records / "exports" / kind / "annotations.csv"
        with path.open(encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle):
                key, name, domain, organism = (
                    json.loads(row[field]) for field in
                    ("ligand_inchikey", "protein_name", "target_domain_id", "organism_scientific_name")
                )
                result[key]["targets"].add((name, domain, organism))
    return {key: {"name": value["name"],
                  "targets": sorted(value["targets"], key=lambda item: tuple(x or "" for x in item))}
            for key, value in result.items()}


def analyze_links(links: list[list], size: int) -> tuple:
    parents = defaultdict(set)
    indegree = Counter()
    for upstream, downstream, *_ in links:
        if upstream not in parents[downstream]:
            parents[downstream].add(upstream)
            indegree[upstream] += 1
    distance = {1: 1}
    pending = deque([1])
    while pending:
        downstream = pending.popleft()
        for upstream in sorted(parents[downstream]):
            if upstream not in distance:
                distance[upstream] = distance[downstream] + 1
                pending.append(upstream)
    if len(distance) != size:
        raise ValueError("A published link graph contains steps unreachable from its final product")

    pending.extend(step for step in range(1, size + 1) if not indegree[step])
    depth = {1: 1}
    order = []
    while pending:
        downstream = pending.popleft()
        order.append(downstream)
        for upstream in sorted(parents[downstream]):
            depth[upstream] = max(depth.get(upstream, 0), depth[downstream] + 1)
            indegree[upstream] -= 1
            if not indegree[upstream]:
                pending.append(upstream)
    cyclic = len(order) != size
    if cyclic:
        order = sorted(distance, key=lambda step: (distance[step], step))
    return list(reversed(order)), None if cyclic else max(depth.values()), sum(
        len(branch) > 1 for branch in parents.values()
    )


def build(records: Path, output: Path, reports: Path) -> None:
    manifest = read_json(records / "manifest.json")
    store = read_json(records / "store" / "manifest.json")
    run = read_json(records / "route-run.json")
    if manifest["record_counts"]["generated"] != 0:
        raise ValueError("This quality rubric expects the pinned overall-reaction publication with zero generated steps")
    output.mkdir()
    drawings = Drawings(output / "molecules")
    rdBase.DisableLog("rdApp.error")
    rdBase.DisableLog("rdApp.warning")
    reactions = []
    lookup = {}
    groups = defaultdict(list)
    by_type = Counter()
    bindings = binding_labels(records, manifest)

    for kind in ("reported", "text_mined"):
        overlap_rows = read_json(records / "exports" / kind / "training-overlap.json")["results"]
        overlaps = {row["record_id"]: row["status"] for row in overlap_rows}
        for record in store_records(records, kind, store):
            by_type[kind] += 1
            key = record["source_manifest_digest"], record["source_record_id"]
            if key not in lookup:
                lookup[key] = len(reactions)
                reactions.append(assess(record, drawings))
            number = lookup[key]
            item = reactions[number]
            if item["id"] != record["standardized_record_id"]:
                raise ValueError(f"Different standardized identities share one source record: {key}")
            item["overlap"].add(overlaps.pop(record["record_id"]))
            product = record["participants"][record["product_participant_index"]]
            product_position = sum(part["role"] == "products"
                                   for part in record["participants"][:record["product_participant_index"]])
            if product["role"] != "products" or product["inchikey"] != record["parent_product"]:
                raise ValueError("Route step product index disagrees with source reaction")
            groups[record["route_id"]].append((
                record["route_position"], number, product_position, record["match"]["ligand_inchikey"],
                record["match"]["comparison"], record["record_id"],
            ))
        if overlaps or by_type[kind] != manifest["record_counts"][kind]:
            raise ValueError(f"Published {kind} steps or overlap records did not reconcile")
        print(f"Read {by_type[kind]:,} {kind} step rows", flush=True)

    route_metadata = read_json(records / "route-metadata.json")
    if route_metadata.keys() != groups.keys():
        raise ValueError("Route metadata and dataset routes have different identifiers")
    route_index = []
    route_data = []
    route_csv = []
    route_quality = Counter()
    route_steps = Counter()
    grade_counts = Counter()
    source_quality = defaultdict(Counter)
    reaction_csv = []
    reaction_index = []
    distinct_by_type = Counter(item["type"] for item in reactions)
    for kind, count in manifest["distinct_source_record_counts"].items():
        if distinct_by_type[kind] != count:
            raise ValueError(f"Distinct {kind} records did not reconcile")
    for route_id, steps in sorted(groups.items(), key=lambda pair: (reactions[pair[1][0][1]]["type"] != "reported", pair[0])):
        route_number = len(route_data)
        metadata = route_metadata.pop(route_id)
        steps.sort()
        root_position, root_record, root_product, ligand, comparison, _ = steps[0]
        if root_position != 1 or [step[0] for step in steps] != list(range(1, len(steps) + 1)):
            raise ValueError(f"Invalid positions in {route_id}")
        root = reactions[root_record]
        root_mol = root["roles"]["products"][root_product]
        binding = bindings.get(ligand, {})
        label = binding.get("name") or ligand
        positions = {reactions[number]["id"]: position for position, number, *_ in steps}
        by_grade = Counter()
        route_step_data = []
        links = [[positions[link["upstream_record_id"]], positions[link["downstream_record_id"]],
                  link["parent_product"], link["basis"], link["evidence"]] for link in metadata["links"]]
        order, longest, branches = analyze_links(links, len(steps))
        unchanged_product = []
        for position, number, product_position, _, _, record_id in steps:
            reaction = reactions[number]
            item = reaction["roles"]["products"][product_position]
            if item["smiles"] is not None and item["smiles"] in reaction["input_smiles"]:
                unchanged_product.append(position)
            by_grade[reaction["grade"]] += 1
            route_steps[reaction["grade"]] += 1
            if position == 1 or not reaction["routes"] or reaction["routes"][-1] != route_number:
                reaction["routes"].append(route_number)
            route_step_data.append([number, product_position, record_id])
        grade = next(grade for grade in reversed(GRADES) if by_grade[grade])
        if unchanged_product or longest is None:
            grade = "Poor"
        elif grade == "Good" and any(link["basis"] != "documented_route_order" for link in metadata["links"]):
            grade = "Medium"
        route_quality[grade] += 1
        gaps = Counter(terminus["state"] for terminus in metadata["termini"])
        termini = [[positions[t["downstream_record_id"]], t["state"], t["precursor_inchikey"]]
                   for t in metadata["termini"]]
        route_index.append({
            "id": route_id, "ligand": ligand, "name": label, "grade": grade, "type": root["type"],
            "source": root["source"], "match": comparison, "length": len(steps), "depth": longest,
            "branches": branches, "gaps": sum(gaps.values()),
            "drawing": root_mol["drawing"], "publication": root["publication"] or root["source_id"],
        })
        route_data.append({"steps": route_step_data, "order": order, "grades": dict(by_grade), "links": links,
                           "termini": termini, "gaps": dict(gaps), "notes": metadata["notes"],
                           "unchanged_product": unchanged_product})
        route_csv.append(dict(
            route_id=route_id, ligand_inchikey=ligand, ligand_name=binding.get("name"),
            route_quality=grade, root_source=root["source"], root_publication=root["publication"],
            identity_match=comparison, step_rows=len(steps), longest_linked_sequence=longest,
            branching_steps=branches, good_steps=by_grade["Good"],
            medium_steps=by_grade["Medium"], poor_steps=by_grade["Poor"], upstream_termini=sum(gaps.values()),
            unchanged_selected_product_positions="; ".join(map(str, unchanged_product)),
            direct_afm_ready=False,
        ))

    for number, item in enumerate(reactions):
        grade = item["grade"]
        grade_counts[grade] += 1
        source_quality[item["source"]][grade] += 1
        item["overlap"] = sorted(item["overlap"])
        route_refs = item["routes"]
        labels = sorted({route_index[route]["name"] for route in route_refs})
        product_img = next((p["drawing"] for p in item["roles"]["products"] if p["drawing"] is not None), None)
        reaction_index.append({
            "id": item["id"], "name": item["source_id"], "grade": grade, "type": item["type"],
            "source": item["source"], "drawing": product_img, "publication": item["publication"],
            "route_count": len(route_refs), "reasons": item["reasons"], "ligand_labels": labels,
        })
        reaction_csv.append(dict(
            reaction_id=item["id"], source_record_id=item["source_id"], source=item["source"],
            record_type=item["type"], publication=item["publication"], source_location=item["location"],
            source_manifest_sha256=item["source_manifest_digest"], licence=item["licence"]["token"],
            quality=grade, quality_reasons="; ".join(REASONS[reason] for reason in item["reasons"]),
            source_atom_mapping=item["mapping"], unaccounted_product_elements="; ".join(item["missing_elements"]),
            route_count=len(route_refs), canonical_structure_signature=item["signature"],
            direct_afm_training_ready=False, direct_afm_evaluation_ready=False,
            training_overlap="; ".join(item["overlap"]), afm_status=AFM_STATUS,
        ))
        del item["input_smiles"]

    counts = {
        "quality_rubric": QUALITY_VERSION, "publication_digest": manifest["digest"],
        "quality_reasons": REASONS, "distinct_reactions": dict(grade_counts),
        "route_step_occurrences": dict(route_steps), "routes": dict(route_quality),
        "by_source": {source: dict(counts) for source, counts in sorted(source_quality.items())},
        "record_types": dict(by_type), "rendered_molecules": len(drawings.ids),
        "drawing_failures": sorted(drawings.failures), "AFM_direct_ready": 0,
        "training_overlap_statuses": dict(Counter("; ".join(item["overlap"]) for item in reactions)),
        "corpus_input_records": sum(row["adapter"].get("record", 0) for row in run["inputs"]),
        "rdkit_version": rdBase.rdkitVersion,
    }
    for kind, entries, size in (("reaction", reactions, 64), ("route", route_data, 80)):
        for start in range(0, len(entries), size):
            chunk_name = f"{kind}-{start // size}"
            write_js(output / f"{chunk_name}.js", f'window.catalogChunks["{chunk_name}"]', entries[start:start + size])
    write_js(output / "index.js", "window.catalogIndex", {
        "counts": counts, "reactions": reaction_index, "routes": route_index,
        "bindings": bindings, "sources": SOURCE_LABELS, "afm_status": AFM_STATUS,
    })
    export_csv(reports / "reaction-quality.csv", reaction_csv)
    export_csv(reports / "route-quality.csv", route_csv)
    write_json(reports / "quality-summary.json", counts)
    print(json.dumps({key: counts[key] for key in ("distinct_reactions", "route_step_occurrences", "routes",
                                                    "rendered_molecules", "training_overlap_statuses")}), flush=True)


def main() -> None:
    home = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--records", type=Path, default=home / "records")
    parser.add_argument("--assets", type=Path, default=home / "catalog" / "assets")
    parser.add_argument("--reports", type=Path, default=home)
    args = parser.parse_args()
    args.reports.mkdir(parents=True, exist_ok=True)
    build(args.records, args.assets, args.reports)


if __name__ == "__main__":
    main()
