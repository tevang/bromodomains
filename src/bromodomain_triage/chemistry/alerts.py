"""Advisory structural-alert annotation (design decision #5).

Catalogues are matched with maintained SMARTS catalogues only — never
hand-written matchers. Every catalogue required by the spec (PAINS A/B/C,
BRENK, NIH, ChEMBL sets) is shipped by ``medchem`` as a curated
:class:`rdkit.Chem.rdfiltercatalog.FilterCatalog`, so the mechanism that
supplies each catalogue is:

==================  ============================  =====================
catalogue (stored)  alert set                     mechanism
==================  ============================  =====================
``pains_a``         PAINS filter set A            medchem ``NamedCatalogs``
``pains_b``         PAINS filter set B            medchem ``NamedCatalogs``
``pains_c``         PAINS filter set C            medchem ``NamedCatalogs``
``brenk``           BRENK alerts                  medchem ``NamedCatalogs``
``nih``             NIH alerts                    medchem ``NamedCatalogs``
``schembl``         ChEMBL structural alerts      medchem ``NamedCatalogs``
==================  ============================  =====================

design.md prefers medchem's curated catalogues where they cover the
required sets and reserves RDKit ``FilterCatalog`` built-ins
(``FilterCatalogParams.FilterCatalogs``) as the fallback for any catalogue
medchem does not ship; medchem 2.1.1 ships all six, so no fallback is in
use. (medchem's catalogues are themselves RDKit ``FilterCatalog``
objects.) A version bump is a reviewable event via the ``uv.lock`` diff.

Alerts are ADVISORY: matching happens once per registered compound and is
materialised as ``alert(compound_id, catalogue, filter_name)`` rows. This
module intentionally exposes no deletion or exclusion API — a compound is
never removed on alert grounds, and the registry stores molecular weight
so downstream capabilities can apply the "<300 Da: advisory only" rule
(spec requirement "Alert annotation is advisory at fragment size").

The additive report screen is pinned to medchem 2.1.1 and separately applies
PAINS A/B/C, alarm-NMR and hitters as aggregation/frequent-hitter risk, plus
reactive/unstable/toxic, BRENK, NIH and SureChEMBL as reactive/unstable-group
risk. ``match_alert_details`` retains every distinct atom set with zero-based
parent indices, canonical matched-fragment SMILES and versioned match/screen
fingerprints. The six-catalogue legacy pair API above is deliberately unchanged.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass

from rdkit import Chem
from rdkit.Chem.rdfiltercatalog import FilterCatalog

import medchem
from medchem.catalogs import NamedCatalogs

from bromodomain_triage.chemistry.standardise import standardise_structure
from bromodomain_triage.promiscuity.models import fingerprint

#: Alert catalogues matched at registration time, in match order. Maps the
#: stored catalogue name to the medchem ``NamedCatalogs`` factory that
#: supplies it (see module docstring for the mechanism table).
ALERT_CATALOGUES: dict[str, str] = {
    "pains_a": "medchem:NamedCatalogs.pains_a",
    "pains_b": "medchem:NamedCatalogs.pains_b",
    "pains_c": "medchem:NamedCatalogs.pains_c",
    "brenk": "medchem:NamedCatalogs.brenk",
    "nih": "medchem:NamedCatalogs.nih",
    "schembl": "medchem:NamedCatalogs.schembl",
}

_cache: dict[str, FilterCatalog] = {}


def _catalog(name: str) -> FilterCatalog:
    """Lazily build (and cache) the medchem FilterCatalog for ``name``."""
    if name not in _cache:
        _cache[name] = getattr(NamedCatalogs, name)()
    return _cache[name]


def match_alerts(mol: Chem.Mol) -> list[tuple[str, str]]:
    """Match ``mol`` against every alert catalogue once.

    Returns a list of ``(catalogue, filter_name)`` hits, one per matched
    filter, sorted for deterministic storage. ``filter_name`` is the
    catalogue's own entry description (e.g. ``ene_rhod_A(235)``). An empty
    list means no alert matched. Advisory only: the caller records the
    flags; nothing here removes or demotes compounds.
    """
    hits: list[tuple[str, str]] = []
    for catalogue in ALERT_CATALOGUES:
        cat = _catalog(catalogue)
        for entry in cat.GetMatches(mol):
            hits.append((catalogue, entry.GetDescription()))
    hits.sort()
    return hits


# --- Additive detailed promiscuity/aggregation screens -------------------

MEDCHEM_VERSION = "2.1.1"
CATALOGUE_RULE_VERSION = "medchem-2.1.1:promiscuity-categories-v1"
AGGREGATION_FREQUENT_HITTER = "aggregation_frequent_hitter_risk"
REACTIVE_UNSTABLE = "reactive_unstable_group"
DETAILED_ALERT_CATALOGUES: dict[str, tuple[str, str]] = {
    "pains_a": (AGGREGATION_FREQUENT_HITTER, "medchem:NamedCatalogs.pains_a"),
    "pains_b": (AGGREGATION_FREQUENT_HITTER, "medchem:NamedCatalogs.pains_b"),
    "pains_c": (AGGREGATION_FREQUENT_HITTER, "medchem:NamedCatalogs.pains_c"),
    "alarm_nmr": (AGGREGATION_FREQUENT_HITTER, "medchem:NamedCatalogs.alarm_nmr"),
    "hitters": (AGGREGATION_FREQUENT_HITTER, "medchem:NamedCatalogs.hitters"),
    "reactive_unstable_toxic": (REACTIVE_UNSTABLE, "medchem:NamedCatalogs.reactive_unstable_toxic"),
    "brenk": (REACTIVE_UNSTABLE, "medchem:NamedCatalogs.brenk"),
    "nih": (REACTIVE_UNSTABLE, "medchem:NamedCatalogs.nih"),
    "schembl": (REACTIVE_UNSTABLE, "medchem:NamedCatalogs.schembl"),
}


@dataclass(frozen=True)
class DetailedAlertMatch:
    category: str
    catalogue: str
    factory: str
    filter_name: str
    atom_indices: tuple[int, ...]
    matched_smiles: str
    match_fingerprint: str

    def to_dict(self) -> dict:
        value = asdict(self)
        value["atom_indices"] = list(self.atom_indices)
        return value


@dataclass(frozen=True)
class DetailedAlertScreen:
    parent_compound_id: str
    parent_smiles: str
    medchem_version: str
    catalogue_rule_version: str
    matches: tuple[DetailedAlertMatch, ...]
    fingerprint: str

    def by_category(self, category: str) -> tuple[DetailedAlertMatch, ...]:
        return tuple(match for match in self.matches if match.category == category)


def _fragment_smiles(mol: Chem.Mol, atom_indices: tuple[int, ...]) -> str:
    return Chem.MolFragmentToSmiles(
        mol,
        atomsToUse=list(atom_indices),
        canonical=True,
        isomericSmiles=True,
    )


def match_alert_details(
    parent: Chem.Mol,
    *,
    parent_compound_id: str,
) -> DetailedAlertScreen:
    """Return every distinct atom-set match on one standardised parent.

    This additive API does not alter :func:`match_alerts` or the registry's
    original six catalogue pairs. Atom indices are zero-based RDKit parent
    indices; true repeats are deduplicated while distinct atom sets remain.
    """

    if medchem.__version__ != MEDCHEM_VERSION:
        raise RuntimeError(
            f"detailed alert contract requires medchem=={MEDCHEM_VERSION}, "
            f"found {medchem.__version__}"
        )
    actual_parent_id = Chem.MolToInchiKey(parent)
    if actual_parent_id != parent_compound_id:
        raise ValueError("alert parent compound identity does not match the RDKit parent")
    parent_smiles = Chem.MolToSmiles(parent, canonical=True, isomericSmiles=True)
    matches: dict[tuple[str, str, tuple[int, ...], str], DetailedAlertMatch] = {}
    for catalogue, (category, factory) in DETAILED_ALERT_CATALOGUES.items():
        catalog = _catalog(catalogue)
        for entry in catalog.GetMatches(parent):
            filter_name = entry.GetDescription()
            for match in entry.GetFilterMatches(parent):
                indices = tuple(sorted({
                    # FilterMatch atomPairs are (query atom, target-parent
                    # atom). Flattening both would invent parent atoms for
                    # non-identity query/target index mappings.
                    int(pair[1])
                    for pair in match.atomPairs
                }))
                if not indices:
                    raise ValueError(
                        f"medchem match {catalogue}/{filter_name} has no atom indices"
                    )
                if min(indices) < 0 or max(indices) >= parent.GetNumAtoms():
                    raise ValueError("medchem returned an out-of-range atom index")
                matched_smiles = _fragment_smiles(parent, indices)
                if not matched_smiles:
                    raise ValueError("medchem matched-substructure SMILES is empty")
                key = (catalogue, filter_name, indices, matched_smiles)
                payload = {
                    "category": category,
                    "catalogue": catalogue,
                    "factory": factory,
                    "filter_name": filter_name,
                    "atom_indices": list(indices),
                    "matched_smiles": matched_smiles,
                    "medchem_version": MEDCHEM_VERSION,
                    "catalogue_rule_version": CATALOGUE_RULE_VERSION,
                }
                matches[key] = DetailedAlertMatch(
                    category=category,
                    catalogue=catalogue,
                    factory=factory,
                    filter_name=filter_name,
                    atom_indices=indices,
                    matched_smiles=matched_smiles,
                    match_fingerprint=fingerprint(payload),
                )
    ordered = tuple(sorted(
        matches.values(),
        key=lambda match: (
            match.category,
            match.catalogue,
            match.filter_name,
            match.atom_indices,
            match.matched_smiles,
        ),
    ))
    screen_fingerprint = fingerprint({
        "parent_compound_id": parent_compound_id,
        "parent_smiles": parent_smiles,
        "medchem_version": MEDCHEM_VERSION,
        "catalogue_rule_version": CATALOGUE_RULE_VERSION,
        "matches": [match.to_dict() for match in ordered],
    })
    return DetailedAlertScreen(
        parent_compound_id=parent_compound_id,
        parent_smiles=parent_smiles,
        medchem_version=MEDCHEM_VERSION,
        catalogue_rule_version=CATALOGUE_RULE_VERSION,
        matches=ordered,
        fingerprint=screen_fingerprint,
    )


def screen_standardised_alerts(source_structure: str) -> DetailedAlertScreen:
    """Standardise at the evidence boundary, then detailed-match the parent."""

    result = standardise_structure(source_structure)
    return match_alert_details(result.parent_mol, parent_compound_id=result.inchikey)


def validate_alert_screen(source_structure: str, claimed: DetailedAlertScreen) -> None:
    """Recompute every parent/match/substructure fingerprint for report gating."""

    expected = screen_standardised_alerts(source_structure)
    if expected != claimed:
        raise ValueError("structural-alert claim is stale or contradicts medchem output")
    parent = standardise_structure(source_structure).parent_mol
    for match in claimed.matches:
        if _fragment_smiles(parent, match.atom_indices) != match.matched_smiles:
            raise ValueError("structural-alert atom indices do not regenerate matched SMILES")


__all__ = [
    "AGGREGATION_FREQUENT_HITTER",
    "ALERT_CATALOGUES",
    "CATALOGUE_RULE_VERSION",
    "DETAILED_ALERT_CATALOGUES",
    "DetailedAlertMatch",
    "DetailedAlertScreen",
    "MEDCHEM_VERSION",
    "REACTIVE_UNSTABLE",
    "match_alert_details",
    "match_alerts",
    "screen_standardised_alerts",
    "validate_alert_screen",
]
