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
"""

from __future__ import annotations

from rdkit import Chem
from rdkit.Chem.rdfiltercatalog import FilterCatalog

from medchem.catalogs import NamedCatalogs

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
