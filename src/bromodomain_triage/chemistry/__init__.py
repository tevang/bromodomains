"""Chemistry curation — single standardisation point for incoming structures.

Every structure entering the project passes through
:func:`curate_structure` exactly once: salt stripping, charge
neutralisation, tautomer canonicalisation and largest-fragment selection
(RDKit ``rdMolStandardize`` substrate), and is identified by the RDKit
default InChIKey of the standardised parent. Source forms are retained as
append-only aliases with mandatory library provenance; stereochemistry
loss fails closed; structural alerts are advisory flags only. See
``openspec/changes/add-chemistry-curation/`` for the design contract.
Usage::

    from bromodomain_triage.chemistry import init_db, curate_structure

    init_db("data/compounds.sqlite")   # explicit init/migration
    compound_id = curate_structure(
        "CN1CCNCC1.Cl",
        source_kind="vendor",
        library_or_catalogue="Enamine building blocks",
    )
"""

from .alerts import ALERT_CATALOGUES, match_alerts
from .errors import (
    ChemistryError,
    RegistryValidationError,
    StandardisationDriftError,
    StandardisationError,
    StereoLossError,
)
from .schema import (
    DEFAULT_REGISTRY_PATH,
    SCHEMA_VERSION,
    SOURCE_KINDS,
    init_db,
)
from .standardise import (
    INCHIKEY_RE,
    StandardisationResult,
    StereoCounts,
    standardise_structure,
    stereo_counts,
)
from .store import CompoundRegistry, curate_structure, validate_alias

__all__ = [
    "ALERT_CATALOGUES",
    "ChemistryError",
    "CompoundRegistry",
    "DEFAULT_REGISTRY_PATH",
    "INCHIKEY_RE",
    "RegistryValidationError",
    "SCHEMA_VERSION",
    "SOURCE_KINDS",
    "StandardisationDriftError",
    "StandardisationError",
    "StandardisationResult",
    "StereoCounts",
    "StereoLossError",
    "curate_structure",
    "init_db",
    "match_alerts",
    "standardise_structure",
    "stereo_counts",
    "validate_alias",
]
