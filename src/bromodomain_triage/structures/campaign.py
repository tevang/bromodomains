"""Fragment-campaign identity derivation (design decision 7).

Campaign identity is derived from RCSB metadata via a documented,
versioned derivation rule: the verbatim ``_struct.title`` of the entry is
matched against an ordered keyword list identifying crystallographic
fragment-screening campaigns (PanDDA-style group depositions; the
5Q/5R/5S/7G/7H/7I XChem series). The raw title is stored on the record
alongside the derived label and the basis string naming the matched
keyword and the rule version (``campaign=...``, ``campaign_basis=...``).
Entries with no campaign keyword carry ``campaign=null`` — the miner
report keeps a campaign census, and the LEDGER infra_note token then
reads ``campaign=none`` (design decision 10).
"""

from __future__ import annotations

import re

#: Rule version; bump when the keyword list or ordering changes (decision 7).
CAMPAIGN_RULE_VERSION = 1

#: Ordered ``(regex, campaign identity)`` keyword rules applied to the
#: entry title (most specific first). The campaign identity identifies
#: the fragment campaign the entry belongs to (spec scenario).
CAMPAIGN_RULES: tuple[tuple[str, str], ...] = (
    (r"xchem", "xchem_fragment_screen"),
    (r"pandda", "pandda_group_deposition"),
    (r"fragment.screen", "fragment_screening"),
    (r"crystallographic screen", "fragment_screening"),
)


def derive_campaign(title: str) -> tuple[str | None, str | None]:
    """Derive ``(campaign, campaign_basis)`` from a verbatim entry title.

    ``campaign_basis`` is ``title_keyword:<matched keyword>,rule_version:<n>``
    — the documented, versioned derivation rule of design decision 7.
    No match → ``(None, None)`` (the record carries ``campaign=none``).
    """
    text = (title or "").casefold()
    for pattern, campaign in CAMPAIGN_RULES:
        match = re.search(pattern, text)
        if match:
            return (campaign, f"title_keyword:{match.group(0)},rule_version:{CAMPAIGN_RULE_VERSION}")
    return (None, None)
