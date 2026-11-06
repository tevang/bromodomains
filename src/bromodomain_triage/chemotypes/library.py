"""Curated acetyl-lysine (KAc) mimetic motif library (design decision 1).

The library is the capability's core asset: ``data/chemotypes/motif_library_v1.json``,
a versioned, curated set of KAc-mimetic motifs as RDKit-parseable SMARTS. Each entry
carries a literature citation (DOIs), the bromodomains the motif has been observed
against, and one or more structural justifications mined from this repository's own
committed structure-evidence store — never from an external data source (design
decision 1; spec: "Acetyl-lysine mimetic motif library").

This module loads the library and validates its *structural* rules (offline,
``__file__``-anchored, zero network I/O):

- every SMARTS parses under RDKit (normative anchor c);
- the 11 spec-mandated motif classes are all covered (normative anchor c);
- the dossier-fixture vocabulary ids (``acetamido-aryl``, ``1-methyl-pyrazole``)
  resolve to library ids (normative anchor d);
- ids are unique and every entry carries at least one justification entry
  (spec scenario: "Motif entry is auditable");
- the file's ``library_version`` equals :data:`MOTIF_LIBRARY_VERSION`.

The *store-backed* justification audit (normative anchor a) lives in
:mod:`bromodomain_triage.chemotypes.audit`.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

from rdkit import Chem

# Version of the committed library file this code expects; bump together with the
# file (data/chemotypes/motif_library_v{N}.json) on any schema/motif change.
MOTIF_LIBRARY_VERSION = "2"

REPO_ROOT = Path(__file__).resolve().parents[3]
LIBRARY_PATH = REPO_ROOT / "data" / "chemotypes" / f"motif_library_v{MOTIF_LIBRARY_VERSION}.json"

# Normative anchor c: the 11 spec-mandated motif classes.
REQUIRED_CLASSES = frozenset(
    {
        "acetamide",
        "n-methyl-amide",
        "3,5-dimethylisoxazole",
        "methyl-triazole",
        "2-pyridone",
        "quinolinone",
        "benzimidazolone",
        "dihydroquinazolinone",
        "1-methyl-pyrazole",
        "thiazole-amide",
        "thiadiazole-amide",
    }
)

# Normative anchor d: fixture-vocabulary ids that must resolve to library ids.
FIXTURE_VOCABULARY_IDS = frozenset({"acetamido-aryl", "1-methyl-pyrazole"})


class LibraryValidationError(ValueError):
    """Raised when the committed motif library fails structural validation."""


@dataclass(frozen=True)
class Justification:
    """One mined structural justification for a motif (spec scenario anchor)."""

    pdb_id: str
    ccd: str
    ligand_instance: str
    target_domain_id: str
    kac_asn_position: int

    @classmethod
    def from_dict(cls, raw: dict) -> "Justification":
        return cls(
            pdb_id=str(raw["pdb_id"]),
            ccd=str(raw["ccd"]),
            ligand_instance=str(raw["ligand_instance"]),
            target_domain_id=str(raw["target_domain_id"]),
            kac_asn_position=int(raw["kac_asn_position"]),
        )


@dataclass(frozen=True)
class Motif:
    """One library motif entry."""

    id: str
    motif_class: str
    smarts: str
    rationale: str
    citation_dois: tuple[str, ...]
    justification: tuple[Justification, ...]
    observed_domains: tuple[str, ...]

    @classmethod
    def from_dict(cls, raw: dict) -> "Motif":
        return cls(
            id=str(raw["id"]),
            motif_class=str(raw["class"]),
            smarts=str(raw["smarts"]),
            rationale=str(raw.get("rationale", "")),
            citation_dois=tuple(str(d) for d in raw["citation_dois"]),
            justification=tuple(Justification.from_dict(j) for j in raw["justification"]),
            observed_domains=tuple(str(d) for d in raw.get("observed_domains", [])),
        )


@dataclass(frozen=True)
class Library:
    """The loaded, validated motif library."""

    version: str
    created: str
    motifs: tuple[Motif, ...]

    @property
    def by_id(self) -> dict[str, Motif]:
        return {m.id: m for m in self.motifs}

    @property
    def covered_classes(self) -> frozenset[str]:
        return frozenset(m.motif_class for m in self.motifs)


def load_library(path: str | Path = LIBRARY_PATH) -> Library:
    """Load the committed library file and validate it (fail hard on violations).

    Offline: reads only the file at *path* (default ``__file__``-anchored).
    """

    path = Path(path)
    raw = json.loads(path.read_text())
    library = Library(
        version=str(raw["library_version"]),
        created=str(raw["created"]),
        motifs=tuple(Motif.from_dict(m) for m in raw["motifs"]),
    )
    validate_library(library, expected_version=MOTIF_LIBRARY_VERSION)
    return library


def validate_library(library: Library, expected_version: str = MOTIF_LIBRARY_VERSION) -> None:
    """Validate structural library rules; raise listing EVERY violation.

    Covers normative anchors c (parseable SMARTS + 11-class minimum coverage) and
    d (fixture-vocabulary ids resolve to library ids).
    """

    errors: list[str] = []

    if library.version != expected_version:
        errors.append(
            f"library_version {library.version!r} != code MOTIF_LIBRARY_VERSION {expected_version!r}"
        )

    ids: list[str] = []
    for motif in library.motifs:
        ids.append(motif.id)
        if Chem.MolFromSmarts(motif.smarts) is None:
            errors.append(f"motif {motif.id!r}: SMARTS not RDKit-parseable: {motif.smarts!r}")
        if not motif.citation_dois:
            errors.append(f"motif {motif.id!r}: no citation DOI")
        if not motif.justification:
            errors.append(
                f"motif {motif.id!r}: no justification entry (spec: every motif "
                "carries at least one PDB entry contacting the KAc asparagine)"
            )
    duplicates = sorted({i for i in ids if ids.count(i) > 1})
    if duplicates:
        errors.append(f"duplicate motif ids: {duplicates}")

    missing = sorted(REQUIRED_CLASSES - library.covered_classes)
    if missing:
        errors.append(f"spec-required motif classes not covered: {missing}")

    unresolved = sorted(FIXTURE_VOCABULARY_IDS - set(ids))
    if unresolved:
        errors.append(f"fixture-vocabulary ids not resolvable to library ids: {unresolved}")

    if errors:
        raise LibraryValidationError(
            "motif library validation failed:\n" + "\n".join(f"  - {e}" for e in errors)
        )
