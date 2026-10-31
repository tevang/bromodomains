"""Multi-domain attribution flagging tests (task 4.3)."""

from __future__ import annotations

import pytest

from bromodomain_triage.ledger import validate_row
from bromodomain_triage.targets import (
    FLAG_CONFIDENCE_CAP,
    FLAG_DOMAIN_ATTRIBUTION_UNVERIFIED,
    Construct,
    check_attribution,
    check_construct_span,
    load_seed,
    resolve,
    row_flags,
)

AMBIGUOUS_ASSAY = (
    "Inhibition of BRD4 by fluorescence polarization binding assay"
    " (ChEMBL; full-length protein)"
)
NAMED_ASSAY = (
    "Inhibition of the first bromodomain (BD1) of human BRD4 by AlphaScreen"
)


@pytest.fixture(scope="module")
def seed():
    return load_seed()


def _domains(seed, accession: str):
    return resolve(accession, seed=seed)


def test_ambiguous_chembl_style_record_is_flagged(seed):
    # Spec scenario "Ambiguous ChEMBL endpoint": multi-domain target, the
    # assay does not identify which domain was measured.
    verdict = check_attribution(_domains(seed, "O60885"), AMBIGUOUS_ASSAY)
    assert verdict.flag == FLAG_DOMAIN_ATTRIBUTION_UNVERIFIED
    assert verdict.multi_domain
    assert not verdict.domain_identified
    assert "confidence downgraded" in verdict.confidence_text
    assert FLAG_DOMAIN_ATTRIBUTION_UNVERIFIED in verdict.confidence_text


def test_domain_named_assay_is_not_flagged(seed):
    verdict = check_attribution(_domains(seed, "O60885"), NAMED_ASSAY)
    assert verdict.flag is None
    assert verdict.domain_identified
    assert verdict.confidence_text == ""
    verdict = check_attribution(
        _domains(seed, "O60885"), "Inhibition of BRD4 BD2 by ITC"
    )
    assert verdict.flag is None


def test_single_bromodomain_unnamed_assay_is_still_flagged(seed):
    # Design decision 5: the seed holds no domain architecture beyond
    # bromodomains, so "assay names no domain" is unverified regardless.
    cecr2 = _domains(seed, "Q9BXF3")  # CECR2: one annotated bromodomain
    assert len(cecr2) == 1
    verdict = check_attribution(cecr2, AMBIGUOUS_ASSAY)
    assert verdict.flag == FLAG_DOMAIN_ATTRIBUTION_UNVERIFIED
    assert not verdict.multi_domain
    assert "regardless" in verdict.confidence_text


def test_source_indicated_other_domains_count_as_multi_domain(seed):
    # A single-bromodomain protein whose source record reports other
    # annotated non-bromodomain domains is treated as multi-domain.
    cecr2 = _domains(seed, "Q9BXF3")
    verdict = check_attribution(
        cecr2, AMBIGUOUS_ASSAY, source_indicates_other_domains=True
    )
    assert verdict.multi_domain
    assert verdict.flag == FLAG_DOMAIN_ATTRIBUTION_UNVERIFIED
    assert "source records additional annotated domains" in verdict.confidence_text


def test_attribution_requires_a_single_accession(seed):
    domains = _domains(seed, "O60885") + _domains(seed, "P25440")
    with pytest.raises(ValueError, match="single accession"):
        check_attribution(domains, AMBIGUOUS_ASSAY)
    with pytest.raises(ValueError):
        check_attribution([], AMBIGUOUS_ASSAY)


def test_row_flags_merge_passes_ledger_validation(seed, make_row):
    domains = _domains(seed, "O60885")
    verdict = check_attribution(domains, AMBIGUOUS_ASSAY)
    base = dict(
        make_row(),
        target_domain_id=domains[0].target_domain_id,
        target_sequence=domains[0].domain_sequence,
        measured_on=domains[0].target_domain_id,
        provenance_kind="chembl_activity_id",
        provenance_ref="CHEMBL3214925",
    )
    merged = {**base, **row_flags(verdict)}
    assert validate_row(merged) == []
    assert merged["infra_note"] == FLAG_DOMAIN_ATTRIBUTION_UNVERIFIED
    assert FLAG_DOMAIN_ATTRIBUTION_UNVERIFIED in merged["confidence_reason"]
    assert "downgraded" in merged["confidence_reason"]


def test_row_flags_unflagged_is_a_noop(seed):
    verdict = check_attribution(_domains(seed, "O60885"), NAMED_ASSAY)
    assert row_flags(verdict) == {}


def test_row_flags_combines_carriers_and_keeps_base_reason(seed, make_row):
    domains = _domains(seed, "Q5A4W8")
    domain = next(r for r in domains if r.start == 206)
    truncated = Construct(
        construct_id="c1", accession="Q5A4W8", start=220, end=400, source="t"
    )
    span = check_construct_span(truncated, domain)
    attribution = check_attribution([domain], AMBIGUOUS_ASSAY)
    flags = row_flags(span, attribution, base_confidence_reason="single replicate")
    assert "construct_does_not_span_domain" in flags["infra_note"]
    assert FLAG_DOMAIN_ATTRIBUTION_UNVERIFIED in flags["infra_note"]
    assert "single replicate" in flags["confidence_reason"]
    merged = dict(
        make_row(),
        target_domain_id=domain.target_domain_id,
        target_sequence=domain.domain_sequence,
        measured_on=domain.target_domain_id,
        **flags,
    )
    assert validate_row(merged) == []


def test_flagged_row_gets_the_confidence_cap(seed, make_row):
    # Spec: a flagged record's confidence SHALL be set accordingly at write
    # time (review round 1 / finding F6). row_flags emits the canonical
    # confidence_value cap so a merged row can never keep a high confidence.
    verdict = check_attribution(_domains(seed, "O60885"), AMBIGUOUS_ASSAY)
    flags = row_flags(verdict)
    assert flags["confidence_value"] == pytest.approx(FLAG_CONFIDENCE_CAP)
    # Merging overrides a writer-supplied high confidence with the cap.
    merged = dict(make_row(confidence_value=0.95), **flags)
    assert merged["confidence_value"] == pytest.approx(FLAG_CONFIDENCE_CAP)
    assert validate_row(merged) == []


def test_confidence_cap_only_lowers(seed):
    # The cap never RAISES a lower writer-assessed confidence.
    verdict = check_attribution(_domains(seed, "O60885"), AMBIGUOUS_ASSAY)
    flags = row_flags(verdict, current_confidence_value=0.2)
    assert flags["confidence_value"] == pytest.approx(0.2)
    flags = row_flags(verdict, current_confidence_value=0.95)
    assert flags["confidence_value"] == pytest.approx(FLAG_CONFIDENCE_CAP)


def test_unflagged_row_emits_no_confidence_value(seed):
    verdict = check_attribution(_domains(seed, "O60885"), NAMED_ASSAY)
    assert "confidence_value" not in row_flags(verdict)
