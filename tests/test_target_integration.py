"""End-to-end offline integration test (task 5.1).

Resolve target → curate construct → flag checks → merge ``row_flags`` into
a ledger-valid row and append it (the archived evidence-ledger API), all
offline against the committed seed.
"""

from __future__ import annotations

from bromodomain_triage.ledger import validate_row
from bromodomain_triage.targets import (
    FLAG_CONSTRUCT_DOES_NOT_SPAN_DOMAIN,
    FLAG_DOMAIN_ATTRIBUTION_UNVERIFIED,
    Construct,
    check_attribution,
    check_construct_span,
    load_constructs,
    register_construct,
    resolve,
    row_flags,
)
from bromodomain_triage.targets.constructs import write_constructs

ASSAY = "Inhibition of C. albicans Bdf1 binding to acetylated histone H4 by assay"


def test_resolve_curate_flag_and_write_with_ledger(ledger, make_row, tmp_path):
    # 1. Resolve the owner-supplied two-domain target (spec scenario).
    domains = resolve("Q5A4W8")
    assert [r.target_domain_id for r in domains] == [
        "Q5A4W8:206-317",
        "Q5A4W8:383-494",
    ]
    domain = domains[0]

    # 2. Curate a reported construct in the registry (spec scenario: the
    #    220-400 construct truths out truncated against 206-317).
    registry = tmp_path / "constructs.json"
    write_constructs([], registry)
    construct = Construct(
        construct_id="inhouse:CABDF1-220-400",
        accession="Q5A4W8",
        start=220,
        end=400,
        source="in-house expression construct CABDF1-220-400",
    )
    register_construct(construct, registry)
    (stored,) = load_constructs(registry)

    # 3. Flag checks: truncated construct is flagged; the assay names no
    #    measured domain, so attribution is unverified.
    span = check_construct_span(stored, domain)
    assert span.flag == FLAG_CONSTRUCT_DOES_NOT_SPAN_DOMAIN
    attribution = check_attribution(domains, ASSAY)
    assert attribution.flag == FLAG_DOMAIN_ATTRIBUTION_UNVERIFIED

    # 4. Merge the canonical-compatible carriers into a ledger row and
    #    append; the row validates and round-trips through the ledger API.
    row = dict(
        make_row(
            target_domain_id=domain.target_domain_id,
            target_sequence=domain.domain_sequence,
            measured_on=domain.target_domain_id,
            assay_method="2D NMR",
            provenance_kind="internal_plate_well",
            provenance_ref="plate9:B03",
        ),
        **row_flags(span, attribution, base_confidence_reason="single replicate"),
    )
    assert validate_row(row) == []
    (row_id,) = ledger.append(row)
    (stored_row,) = ledger.query({"id": row_id})
    assert stored_row["target_domain_id"] == "Q5A4W8:206-317"
    assert stored_row["infra_note"] == (
        f"{FLAG_CONSTRUCT_DOES_NOT_SPAN_DOMAIN} "
        f"{FLAG_DOMAIN_ATTRIBUTION_UNVERIFIED}"
    )
    assert "single replicate" in stored_row["confidence_reason"]


def test_spanning_construct_domain_named_assay_leaves_row_clean(ledger, make_row):
    domains = resolve("Q5A4W8")
    domain = domains[0]
    construct = Construct(
        construct_id="c-full", accession="Q5A4W8", start=180, end=330, source="t"
    )
    span = check_construct_span(construct, domain)
    attribution = check_attribution(domains, "Inhibition of BDF1 bromodomain 1 (BD1)")
    assert span.flag is None and attribution.flag is None
    row = dict(
        make_row(
            target_domain_id=domain.target_domain_id,
            target_sequence=domain.domain_sequence,
            measured_on=domain.target_domain_id,
        ),
        **row_flags(span, attribution),
    )
    assert row["confidence_reason"] == "single-concentration screen; repeat pending"
    assert validate_row(row) == []
    (row_id,) = ledger.append(row)
    (stored_row,) = ledger.query({"id": row_id})
    assert stored_row["infra_note"] is None
