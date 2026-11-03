"""Chemotype matching: curated KAc-mimetic motif library, audit, census, matching.

Design sources: ``openspec/changes/add-chemotype-matching/{proposal,design,specs}``.

- :mod:`bromodomain_triage.chemotypes.library` — the curated motif library
  (``data/chemotypes/motif_library_v1.json``) and its structural validation
  (SMARTS parseability, minimum class coverage, fixture-vocabulary ids;
  normative anchors c and d).
- :mod:`bromodomain_triage.chemotypes.audit` — store-backed justification audit
  (normative anchor a).
- :mod:`bromodomain_triage.chemotypes.census` — per-motif prevalence census over
  the two committed binder sets (design decision 2).
- :mod:`bromodomain_triage.chemotypes.matching` — substructure/MMP/NN matching
  against the two binder sets plus the sub-300-Da Murcko-scaffold suppression
  rule (normative anchor b).
- :mod:`bromodomain_triage.chemotypes.matches` — committed match-artefact writer
  (design decision 5) with ``group = "ungrouped"`` threading (design decision 6).
"""

from bromodomain_triage.chemotypes.library import (
    LIBRARY_PATH,
    MOTIF_LIBRARY_VERSION,
    Library,
    LibraryValidationError,
    Motif,
    load_library,
    validate_library,
)

__all__ = [
    "LIBRARY_PATH",
    "MOTIF_LIBRARY_VERSION",
    "Library",
    "LibraryValidationError",
    "Motif",
    "load_library",
    "validate_library",
]
