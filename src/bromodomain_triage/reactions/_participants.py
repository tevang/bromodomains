"""Read source-declared participants without changing their recorded roles."""

from __future__ import annotations

from dataclasses import dataclass
import re
from typing import Iterator, Literal

from rdkit import Chem
from rdkit.Chem import rdChemReactions

Role = Literal["reactants", "agents", "products"]
ROLES: tuple[Role, ...] = ("reactants", "agents", "products")
_FRAGMENT_GROUP = re.compile(r"(?<=[|,])f:(\d+(?:\.\d+)+(?:,\d+(?:\.\d+)+)*)(?=[,|])")
_FRAGMENT_MARKER = re.compile(r"(?<=[|,])f:")
_ATOM_MAP = re.compile(r":\d+(?=\])")
_SUPPORTED_ORD_FORMATS = ("CXSMILES", "SMILES", "MOLBLOCK", "INCHI")


@dataclass(frozen=True)
class SourceParticipant:
    role: Role
    source_role: str | None
    locations: tuple[str, ...]
    source_structure: str | None
    structure_format: str | None
    identity_input: str | None
    cx_extension: str | None = None


def _dot_components(side: str) -> list[str]:
    if not side:
        return []
    start = depth = 0
    components = []
    for offset, char in enumerate(side):
        if char == "(":
            depth += 1
        elif char == ")":
            depth -= 1
        elif char == "." and depth == 0:
            components.append(side[start:offset])
            start = offset + 1
        if depth < 0:
            raise ValueError("unbalanced reaction SMILES parentheses")
    components.append(side[start:])
    if depth or not all(components):
        raise ValueError("unbalanced reaction SMILES or empty dot component")
    return components


def _unwrapped(component: str) -> str:
    # Reaction SMILES uses surrounding parentheses to group a disconnected
    # molecule. They are not needed when parsing the component by itself.
    if component.startswith("(") and component.endswith(")"):
        return component[1:-1]
    return component


def _groups(cx: str, fragment_count: int) -> tuple[tuple[int, ...], ...]:
    if not cx:
        return ()
    # A comma in the contents of an atom-label field does not start a CX field.
    extensions = re.sub(r"\$[^$]*\$", "", cx)
    encoded = _FRAGMENT_GROUP.findall(extensions)
    if len(encoded) != len(_FRAGMENT_MARKER.findall(extensions)):
        raise ValueError("malformed CXSMILES fragment group")
    groups = tuple(tuple(int(index) for index in group.split("."))
                   for field in encoded for group in field.split(","))
    indexes = [index for group in groups for index in group]
    if len(set(indexes)) != len(indexes) or any(index >= fragment_count for index in indexes):
        raise ValueError("overlapping or out-of-range CXSMILES fragment group")
    return groups


def _molecule_identity_input(molecule: Chem.Mol) -> str:
    for atom in molecule.GetAtoms():
        atom.SetAtomMapNum(0)
    for group in molecule.GetStereoGroups():
        if group.GetGroupType() == Chem.StereoGroupType.STEREO_ABSOLUTE:
            continue
        # InChI represents tagged atoms from relative/mixture groups as if
        # they were absolute. Leave those assignments unspecified for identity.
        for atom in group.GetAtoms():
            atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        for bond in group.GetBonds():
            bond.SetStereo(Chem.BondStereo.STEREONONE)
            bond.SetBondDir(Chem.BondDir.NONE)
    flags = (Chem.CXSmilesFields.CX_RADICALS | Chem.CXSmilesFields.CX_COORDINATE_BONDS |
             Chem.CXSmilesFields.CX_ZERO_BONDS | Chem.CXSmilesFields.CX_BOND_ATROPISOMER)
    return Chem.MolToCXSmiles(molecule, Chem.SmilesWriteParams(), flags)


def identity_input(text: str, kind: str) -> str:
    """Clear mapping without discarding source-encoded chemical features."""
    if kind == "SMILES" and not any(char.isspace() for char in text):
        return _ATOM_MAP.sub("", text)
    if kind == "MOLBLOCK":
        molecule = Chem.MolFromMolBlock(text)
    elif kind == "INCHI":
        molecule = Chem.MolFromInchi(text)
    else:
        params = Chem.SmilesParserParams()
        params.parseName = False
        molecule = Chem.MolFromSmiles(text, params)
    if molecule is None or molecule.GetNumAtoms() == 0:
        raise ValueError(f"cannot parse {kind} structure")
    return _molecule_identity_input(molecule)


def reaction_smiles_participants(
    source: str,
) -> tuple[tuple[SourceParticipant, ...], tuple[tuple[int, ...], ...]]:
    split = source.split(maxsplit=1)
    if not split:
        raise ValueError("empty reaction SMILES")
    core, *suffix = split
    cx = suffix[0] if suffix else ""
    sides = core.split(">")
    if len(sides) != 3:
        raise ValueError("reaction SMILES requires three sides")
    fragments = [(role, fragment) for role, side in zip(ROLES, sides, strict=True)
                 for fragment in _dot_components(side)]
    groups = _groups(cx, len(fragments))

    rich_cx = bool(cx and not re.fullmatch(r"\|f:[\d.,]+\|", cx))
    molecules: tuple[Chem.Mol, ...] = ()
    if rich_cx:
        if not (cx.startswith("|") and cx.endswith("|")):
            raise ValueError("invalid reaction CXSMILES extension")
        reaction = rdChemReactions.ReactionFromSmiles(source)
        if reaction is None:
            raise ValueError("cannot parse reaction CXSMILES")
        molecules = (*reaction.GetReactants(), *reaction.GetAgents(), *reaction.GetProducts())
        if len(molecules) != len(fragments):
            raise ValueError("CXSMILES molecule count disagrees with source roles")

    # Group a declared salt/mixture before parent selection. Cross-role groups
    # stay visible as source metadata while their components retain their roles.
    same_side = [tuple(sorted(group)) for group in groups
                 if len({fragments[index][0] for index in group}) == 1]
    groups_by_index = {index: group for group in same_side for index in group}
    participants = []
    for index, (role, _) in enumerate(fragments):
        group = groups_by_index.get(index, (index,))
        if index != group[0]:
            continue
        raw = ".".join(fragments[item][1] for item in group)
        if rich_cx:
            molecule = molecules[index]
            for item in group[1:]:
                molecule = Chem.CombineMols(molecule, molecules[item])
            prepared = _molecule_identity_input(molecule)
            kind = "CXSMILES"
        else:
            prepared = ".".join(_unwrapped(fragments[item][1]) for item in group)
            kind = "SMILES"
        participants.append(SourceParticipant(role, role, tuple(f"fragment[{i}]" for i in group),
                                             raw, kind, prepared, cx or None))
    return tuple(participants), groups


def _ord_compound(compound: dict, role: Role, location: str) -> SourceParticipant:
    source_role = compound.get("reaction_role")
    for kind in _SUPPORTED_ORD_FORMATS:
        for index, identifier in enumerate(compound.get("identifiers", ())):
            value = identifier.get("value")
            if identifier.get("type") == kind and isinstance(value, str) and value.strip():
                return SourceParticipant(role, source_role, (f"{location}.identifiers[{index}]",),
                                         value, kind, value)
    return SourceParticipant(role, source_role, (location,), None, None, None)


def _ord_input(group: dict, location: str, *, workup: bool = False) -> Iterator[SourceParticipant]:
    for index, component in enumerate(group.get("components", ())):
        role = "reactants" if not workup and component.get("reaction_role") == "REACTANT" else "agents"
        yield _ord_compound(component, role, f"{location}.components[{index}]")
    for index, _ in enumerate(group.get("crude_components", ())):
        yield SourceParticipant("agents", None, (f"{location}.crude_components[{index}]",), None, None, None)


def ord_participants(fields: dict) -> Iterator[SourceParticipant]:
    for name, group in sorted(fields.get("inputs", {}).items()):
        yield from _ord_input(group, f"inputs[{name!r}]")
    for number, workup in enumerate(fields.get("workups", ())):
        yield from _ord_input(workup.get("input", {}), f"workups[{number}].input", workup=True)
    for outcome_number, outcome in enumerate(fields.get("outcomes", ())):
        for product_number, product in enumerate(outcome.get("products", ())):
            yield _ord_compound(product, "products", f"outcomes[{outcome_number}].products[{product_number}]")
