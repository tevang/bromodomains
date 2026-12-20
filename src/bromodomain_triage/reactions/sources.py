"""Explicit data terms and fail-closed source admission."""
from __future__ import annotations

import hashlib
import re
from collections.abc import Callable

from .models import Licence, SourceManifest, SourceOutcome

# These describe known source terms; a manifest must still carry the applicable
# terms for the actual distribution (and, for literature, the individual article).
LICENCE_REGISTRY = {
    "uspto": Licence(
        "CC0-1.0",
        "https://creativecommons.org/publicdomain/zero/1.0/legalcode",
        "Lowe, Daniel (2017). Chemical reactions from US patents (1976–Sep2016). "
        "Figshare, version 1. https://doi.org/10.6084/m9.figshare.5104873.v1",
    ),
    "ord": Licence("CC-BY-SA-4.0", "https://creativecommons.org/licenses/by-sa/4.0/", "Kearnes et al., The Open Reaction Database, J. Am. Chem. Soc. 2021, 143, 18820–18826, doi:10.1021/jacs.1c09820."),
    "surechembl": Licence("SureChEMBL-attribution", "SureChEMBL source-specific terms; verify the terms of the distribution used", "Attribution to SureChEMBL is required."),
    "surechembl_ebi_bulk": Licence(
        "CC-BY-4.0",
        "https://creativecommons.org/licenses/by/4.0/",
        "EMBL-EBI SureChEMBL bulk data. https://ftp.ebi.ac.uk/pub/databases/chembl/SureChEMBL/bulk_data/README.txt",
    ),
}


def licence_for_source(source: str, *, article_licence: Licence | None = None) -> Licence:
    """Return a known source licence, requiring article-specific terms for Europe PMC."""
    key = source.strip().lower()
    if key in {"europe_pmc", "europe pmc"}:
        if not isinstance(article_licence, Licence):
            raise ValueError("Europe PMC requires explicit per-article licence terms")
        return article_licence
    try:
        return LICENCE_REGISTRY[key]
    except KeyError as exc:
        raise ValueError(f"unknown source terms: {source}") from exc


_REFUSED = re.compile(r"(?i)(reaxys|scifinder|sci[ -]?finder|pistachio|(?<![a-z])cas(?![a-z]))")


def admit_source(manifest: SourceManifest, content: bytes | None = None, *,
                 transport: Callable[[str], bytes] | None = None) -> SourceOutcome:
    """Check origin and terms before any transport, then verify the exact bytes.

    Callers must supply the original corpus name in ``origin`` even for mirrors,
    excerpts, and generated derivatives; prohibited origins cannot be substituted.
    """
    names = " ".join((manifest.source, manifest.distribution, manifest.origin, manifest.source_uri))
    if _REFUSED.search(names):
        return SourceOutcome(manifest.source, "source_refused", "Prohibited subscription corpus or derivative; redistribution and extraction are not admitted.")
    if manifest.licence == LICENCE_REGISTRY["surechembl"]:
        return SourceOutcome(manifest.source, "source_refused", "SureChEMBL distribution-specific data terms have not been supplied.")
    if not manifest.redistribution_allowed or not manifest.automated_extraction_allowed:
        return SourceOutcome(manifest.source, "source_refused", "Distribution terms do not permit redistribution and automated extraction.")
    if content is None:
        if transport is None:
            return SourceOutcome(manifest.source, "source_unavailable", "No source bytes or transport supplied.")
        try:
            content = transport(manifest.source_uri)
        except Exception as exc:
            return SourceOutcome(manifest.source, "source_unavailable", f"Source retrieval failed: {type(exc).__name__}")
    if not isinstance(content, bytes):
        raise TypeError("source content must be bytes")
    observed = hashlib.sha256(content).hexdigest()
    if observed != manifest.sha256:
        return SourceOutcome(manifest.source, "source_integrity_failed", "Content digest mismatch.", manifest.sha256, observed)
    return SourceOutcome(manifest.source, "admitted", "Explicit terms and content digest verified.", manifest.sha256, observed)
