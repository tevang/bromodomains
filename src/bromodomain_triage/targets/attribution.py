"""Multi-domain attribution checking (spec: "Multi-domain attribution is
flagged").

A bioactivity record against a bromodomain protein whose assay description
does not name the measured domain enters the ledger with the
``domain_attribution_unverified`` flag and downgraded confidence guidance
(design decision 4 carriers: ``infra_note`` token + ``confidence_reason``
text; use :func:`bromodomain_triage.targets.flags.row_flags` to merge).

Design decision 5: "multi-domain" means more than one annotated domain
occurrence in the curated seed (bromodomains) or a source record that
indicates additional annotated domains. Because the curated seed holds no
domain architecture beyond bromodomains, the checker treats "assay names
no domain" as unverified *regardless* of the apparent bromodomain count
(the seed cannot rule out other domains); the multi-domain determination
is still reported in the verdict for confidence wording.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

from .model import DomainTarget

#: Canonical infra_note token (spec scenario "Ambiguous ChEMBL endpoint").
FLAG_DOMAIN_ATTRIBUTION_UNVERIFIED = "domain_attribution_unverified"

#: Descriptions that identify the measured bromodomain: "BD1"/"BD 2"/
#: "bromodomain 2", "first/second (bromo)domain", ordinal/N-/C-terminal
#: forms. Only an explicit domain designation counts — the bare word
#: "bromodomain" does not.
_DOMAIN_NAMED_PATTERNS = tuple(
    re.compile(pattern, re.IGNORECASE)
    for pattern in (
        r"\bbd\s*[-_]?\s*[1-9]\b",  # BD1, BD-2, bd 3
        r"\bbd\s*[-_]?\s*([iv]{1,3}|iv)\b",  # BD I, BD-II
        r"\bbromodomain\s+([1-9]|[iv]{1,3}|iv|one|two|three|four|first|second"
        r"|third|fourth|n-terminal|c-terminal|n-terminal-most)\b",
        r"\b(first|second|third|fourth|n-terminal|c-terminal|n-terminal-most"
        r"|c-terminal-most)\s+bromodomain\b",
    )
)


def assay_names_domain(assay_description: str) -> bool:
    """True when the assay text explicitly identifies the measured domain."""
    text = assay_description or ""
    return any(pattern.search(text) for pattern in _DOMAIN_NAMED_PATTERNS)


@dataclass(frozen=True)
class AttributionVerdict:
    """Outcome of an attribution check; a :class:`FlagCarrier`.

    - ``domain_count``: annotated bromodomain occurrences of the target.
    - ``source_indicates_other_domains``: the source record reports
      additional annotated (non-bromodomain) domains.
    - ``domain_identified``: the assay description names the measured
      domain.
    - ``flag``: ``domain_attribution_unverified`` when the measured domain
      is not identified, else ``None``.
    - ``confidence_text``: the downgraded-confidence guidance carried into
      the ledger ``confidence_reason`` when the flag fires.
    """

    domain_count: int
    source_indicates_other_domains: bool
    domain_identified: bool
    flag: str | None
    confidence_text: str

    @property
    def multi_domain(self) -> bool:
        """Design decision 5: multiple seed domains or source-reported
        additional annotated domains."""
        return self.domain_count > 1 or self.source_indicates_other_domains


def check_attribution(
    domains: list[DomainTarget] | tuple[DomainTarget, ...],
    assay_description: str,
    *,
    source_indicates_other_domains: bool = False,
) -> AttributionVerdict:
    """Decide whether the measured domain of an assay is identified.

    ``domains`` are the curated records of the assayed protein (e.g. from
    :func:`bromodomain_triage.targets.resolve`). When the assay description
    names the measured domain (``BD1``, "first bromodomain", ...) the
    verdict is unflagged; otherwise it carries
    ``domain_attribution_unverified`` plus downgraded confidence guidance.
    """
    if not domains:
        raise ValueError("at least one curated domain record is required")
    accessions = {record.accession for record in domains}
    if len(accessions) != 1:
        raise ValueError(
            "attribution is checked per protein: pass the curated domain"
            f" records of a single accession, got {sorted(accessions)}"
        )
    domain_count = len(domains)
    identified = assay_names_domain(assay_description)
    if identified:
        return AttributionVerdict(
            domain_count=domain_count,
            source_indicates_other_domains=source_indicates_other_domains,
            domain_identified=True,
            flag=None,
            confidence_text="",
        )
    accession = domains[0].accession
    multi_domain = domain_count > 1 or source_indicates_other_domains
    if multi_domain:
        reason = (
            f"target {accession} is a multi-domain protein"
            f" ({domain_count} annotated bromodomain(s)"
            + (
                "; source records additional annotated domains"
                if source_indicates_other_domains
                else ""
            )
            + ") and the assay does not identify which domain was measured"
        )
    else:
        reason = (
            f"the curated seed holds no domain architecture for {accession}"
            " beyond bromodomains, so the assay naming no measured domain"
            " leaves attribution unverified regardless (design decision 5)"
        )
    confidence_text = (
        f"{FLAG_DOMAIN_ATTRIBUTION_UNVERIFIED}: {reason}; confidence"
        " downgraded accordingly — treat the activity as not verified for"
        " any single bromodomain"
    )
    return AttributionVerdict(
        domain_count=domain_count,
        source_indicates_other_domains=source_indicates_other_domains,
        domain_identified=False,
        flag=FLAG_DOMAIN_ATTRIBUTION_UNVERIFIED,
        confidence_text=confidence_text,
    )
