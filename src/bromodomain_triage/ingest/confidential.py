"""Confidentiality marking and the egress guard (design decision 5).

Confidentiality is *computed from provenance*, never stored as a flag:
a compound is confidential iff the compound registry holds at least one
alias with ``source_kind="in_house"`` for it. Because in-house screens
only ever register through ``curate_structure`` with
``source_kind="in_house"`` (and plate/well, which chemistry-curation
enforces), every ingested fragment is confidential by default (spec:
"Confidential by default").

:func:`assert_egress_allowed` is the reusable guard every later
external-calling capability must call first. A structure argument is
resolved through chemistry-curation's standardiser, so confidentiality
follows the PARENT identity: a public-looking salt of an in-house
fragment standardises to the same confidential parent and is still
refused. The guard raises :class:`EgressRefused` naming the compound
unless ``allow_external_egress`` is true; public-only compounds pass.
"""

from __future__ import annotations

from bromodomain_triage.chemistry import CompoundRegistry, standardise_structure
from bromodomain_triage.chemistry.standardise import INCHIKEY_RE

from .errors import EgressRefused

#: The registry alias source kind that marks in-house provenance.
IN_HOUSE_SOURCE_KIND = "in_house"


def is_confidential(compound_id: str, registry: CompoundRegistry) -> bool:
    """True iff the registry holds >=1 in-house alias for ``compound_id``.

    The check is identity-based: salts, tautomers and protonation
    variants do not matter because they all collapse to the same
    standardised parent (and hence the same compound_id) at registration.
    """
    return any(
        alias["source_kind"] == IN_HOUSE_SOURCE_KIND
        for alias in registry.get_aliases(compound_id)
    )


def assert_egress_allowed(
    structure_or_id: str,
    registry: CompoundRegistry,
    *,
    allow_external_egress: bool = False,
) -> str:
    """Refuse external transmission of a confidential compound.

    Accepts a compound id (InChIKey) or a structure (SMILES/molblock).
    Structure arguments are standardised through chemistry-curation
    first, so a salt of an in-house fragment resolves to the confidential
    parent and is refused. Returns the resolved ``compound_id`` when
    transmission is allowed — either because the compound is not
    confidential (public catalogues only, or unknown to the registry) or
    because ``allow_external_egress`` is explicitly true. Raises
    :class:`EgressRefused` naming the compound otherwise.
    """
    if not isinstance(structure_or_id, str) or not structure_or_id.strip():
        raise ValueError(
            f"structure_or_id must be a non-empty string, got {structure_or_id!r}"
        )
    text = structure_or_id.strip()
    if INCHIKEY_RE.match(text):
        compound_id = text
    else:
        compound_id = standardise_structure(text).inchikey
    if is_confidential(compound_id, registry) and not allow_external_egress:
        raise EgressRefused(compound_id)
    return compound_id
