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
refused. Stereochemistry is handled the same fail-closed way (review
finding F3, design decision 5): the guard matches confidentiality on
the 14-char InChIKey connectivity SKELETON (the first block) — block 2
encodes stereochemistry, so a stereo-stripped sketch of an in-house
chiral fragment keeps the skeleton but lands on a DIFFERENT
compound_id, and identity-only matching would let "structures derived
from" a confidential compound escape (spec: "the compound (or a
structure derived from it)"). The skeleton test is deliberately
stricter than compound-identity confidentiality: an achiral public
analogue of an in-house chiral compound is refused too — for
confidential structures, fail-closed is correct. The guard raises
:class:`EgressRefused` naming the compound unless
``allow_external_egress`` is true; public-only compounds pass.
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
    standardised parent (and hence the same compound_id) at
    registration. This is the compound-level confidentiality predicate
    (design decision 5); :func:`assert_egress_allowed` applies the
    STRICTER skeleton-level test on top of it (review finding F3), so
    true here implies refused there, but not the converse.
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
    parent and is refused. Confidentiality is matched on the 14-char
    InChIKey skeleton (review finding F3): ANY registered compound
    sharing the resolved skeleton that carries an in-house alias makes
    the transmission confidential, so a stereo-stripped export of an
    in-house chiral fragment is refused even though its compound id is
    unknown to the registry. Returns the resolved ``compound_id`` when
    transmission is allowed — either because no in-house provenance
    shares the skeleton (public catalogues only, or unknown to the
    registry) or because ``allow_external_egress`` is explicitly true.
    Raises :class:`EgressRefused` naming the resolved compound otherwise.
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
    # Skeleton = the 14-char connectivity hash (first InChIKey block);
    # the registry returns in-house ids on that skeleton, which includes
    # compound_id itself whenever it is confidential by identity.
    skeleton = compound_id.split("-", 1)[0]
    if not allow_external_egress and registry.inhouse_compound_ids_on_skeleton(skeleton):
        raise EgressRefused(compound_id)
    return compound_id
