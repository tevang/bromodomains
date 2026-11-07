"""Shared validated residue/model value objects."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Mapping

from bromodomain_triage.targets.model import DomainTarget
from bromodomain_triage.structures.mmcif import AtomRecord


@dataclass(frozen=True)
class CoordinateResidue:
    """One residue with selected primary-altloc heavy atoms."""

    domain_position: int
    residue_name: str
    atoms: tuple[AtomRecord, ...]
    label_seq: int | None = None
    uniprot_position: int | None = None

    def atom(self, name: str) -> AtomRecord | None:
        matches = [atom for atom in self.atoms if atom.atom_name.strip().upper() == name.upper()]
        if len(matches) > 1:
            raise ValueError(
                f"ambiguous primary-altloc atom {name} at domain position {self.domain_position}"
            )
        return matches[0] if matches else None


@dataclass(frozen=True)
class CoordinateModel:
    """One selected domain model plus complete public/prediction provenance."""

    target: DomainTarget
    residues: Mapping[int, CoordinateResidue]
    provenance: Mapping[str, object] = field(default_factory=dict)
    resolution_angstrom: float | None = None
    pocket_plddt: Mapping[str, float | int | None] = field(default_factory=dict)

    def residue(self, domain_position: int) -> CoordinateResidue | None:
        return self.residues.get(domain_position)
