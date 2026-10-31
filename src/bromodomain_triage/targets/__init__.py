"""Target curation — UniProt-anchored bromodomain target identity.

Implements the ``target-curation`` capability (``openspec/changes/
add-target-curation``): one immutable :class:`DomainTarget` record per
annotated bromodomain occurrence, an offline-first curated seed table
(``data/targets/targets_seed.json``) with an online refresh entry point
(``bromodomain_triage.targets.seed_builder``), a mention-resolution API,
a construct-boundary registry with span checks, and the multi-domain
attribution checker whose flags ride canonical ledger fields via
:func:`row_flags` (design decision 4).

This package must never depend on RDKit and must never call the network
except inside the explicit seed-builder entry point (design decision 1).
"""

from .attribution import (
    FLAG_DOMAIN_ATTRIBUTION_UNVERIFIED,
    AttributionVerdict,
    check_attribution,
)
from .constructs import (
    DEFAULT_CONSTRUCTS_PATH,
    FLAG_CONSTRUCT_DOES_NOT_SPAN_DOMAIN,
    Construct,
    SpanCheck,
    check_construct_span,
    load_constructs,
    register_construct,
)
from .flags import FLAG_CONFIDENCE_CAP, FlagCarrier, row_flags
from .model import DomainTarget
from .seed import (
    DEFAULT_SEED_PATH,
    AmbiguousTargetError,
    TargetNotFoundError,
    TargetResolutionError,
    TargetSeed,
    load_seed,
    resolve,
)

__all__ = [
    "DEFAULT_CONSTRUCTS_PATH",
    "DEFAULT_SEED_PATH",
    "FLAG_CONFIDENCE_CAP",
    "FLAG_CONSTRUCT_DOES_NOT_SPAN_DOMAIN",
    "FLAG_DOMAIN_ATTRIBUTION_UNVERIFIED",
    "AmbiguousTargetError",
    "AttributionVerdict",
    "Construct",
    "DomainTarget",
    "FlagCarrier",
    "SpanCheck",
    "TargetNotFoundError",
    "TargetResolutionError",
    "TargetSeed",
    "check_attribution",
    "check_construct_span",
    "load_constructs",
    "load_seed",
    "register_construct",
    "resolve",
    "row_flags",
]
