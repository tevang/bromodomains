"""Curated target/domain attribution and source-faithful assay binding."""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass

from bromodomain_triage.bioactivity.ledger_writer import _attribute
from bromodomain_triage.orchestration.errors import ContractError
from bromodomain_triage.targets.attribution import FLAG_DOMAIN_ATTRIBUTION_UNVERIFIED
from bromodomain_triage.targets.constructs import Construct, check_construct_span
from bromodomain_triage.targets.flags import FLAG_CONFIDENCE_CAP
from bromodomain_triage.targets.model import DomainTarget
from bromodomain_triage.targets.seed import TargetSeed, resolve

from .models import ExtractionCandidate, LiteratureDocument, _nonempty, _sha256, fingerprint


@dataclass(frozen=True)
class TargetResolutionContext(LiteratureDocument):
    """Authentic target-resolution inputs reviewed alongside their bindings.

    ``target_domain_id`` is an explicit curated construct/domain selection, never
    an output copied back from a binding. The candidate key binds this record to
    the source-bound extraction whose protein mention and assay prose are reused.
    """

    candidate_key: str
    organism: str | None = None
    target_domain_id: str | None = None
    constructs: tuple[Construct, ...] = ()

    def __post_init__(self) -> None:
        super().__post_init__()
        _sha256(self.candidate_key, "target resolution candidate_key")
        for name in ("organism", "target_domain_id"):
            value = getattr(self, name)
            if value is not None:
                _nonempty(value, f"target resolution {name}")

    @classmethod
    def for_candidate(
        cls,
        candidate: ExtractionCandidate,
        *,
        organism: str | None = None,
        target_domain_id: str | None = None,
        constructs: tuple[Construct, ...] = (),
    ) -> "TargetResolutionContext":
        return cls(
            candidate_key=candidate.content_key, organism=organism,
            target_domain_id=target_domain_id, constructs=constructs,
        )

    @classmethod
    def from_dict(cls, document: Mapping[str, object]) -> "TargetResolutionContext":
        if isinstance(document, Mapping) and "constructs" in document:
            raw_constructs = document["constructs"]
            if not isinstance(raw_constructs, (list, tuple)):
                raise ContractError("target resolution constructs must be an array")
            constructs = []
            expected_fields = {"construct_id", "accession", "start", "end", "source", "notes"}
            for raw in raw_constructs:
                if not isinstance(raw, Mapping) or set(raw) != expected_fields:
                    raise ContractError("target resolution construct fields are missing or unknown")
                try:
                    constructs.append(Construct(**dict(raw)))
                except (TypeError, ValueError) as exc:
                    raise ContractError("target resolution construct is malformed") from exc
            document = {**document, "constructs": tuple(constructs)}
        return super().from_dict(document)

    def resolve(
        self,
        candidate: ExtractionCandidate,
        seed: TargetSeed,
    ) -> tuple["TargetAssayBinding", ...]:
        if self.candidate_key != candidate.content_key:
            raise ContractError("target resolution context does not bind the extracted candidate")
        return resolve_target_assay(
            candidate, seed, organism=self.organism,
            target_domain_id=self.target_domain_id, constructs=self.constructs,
        )


@dataclass(frozen=True)
class TargetAssayBinding(LiteratureDocument):
    candidate_key: str
    target_domain_id: str
    target_sequence: str
    assay_method: str
    assay_observable: str
    outcome: str
    source_relation: str | None = None
    source_outcome: str | None = None
    value: float | None = None
    units: str | None = None
    threshold_value: float | None = None
    threshold_comparator: str | None = None
    attribution_flag: str | None = None
    construct_flag: str | None = None
    confidence_cap: float | None = None
    binding_fingerprint: str = ""

    def __post_init__(self) -> None:
        super().__post_init__()
        if self.outcome not in {"active", "inactive", "inconclusive"}:
            raise ContractError("unsupported resolved outcome; use inconclusive")
        if (self.value is None) != (self.units is None):
            raise ContractError("target/assay value and units must be paired")
        if (self.threshold_value is None) != (self.threshold_comparator is None):
            raise ContractError("target/assay actual threshold value/comparator must be paired")
        if self.outcome in {"active", "inactive"} and self.threshold_value is None:
            raise ContractError("definitive calls require their actual source threshold")
        if self.confidence_cap is not None and self.confidence_cap > FLAG_CONFIDENCE_CAP:
            raise ContractError("flagged target attribution confidence cap exceeded")
        if (self.attribution_flag or self.construct_flag) and self.confidence_cap is None:
            raise ContractError("target/construct flags require confidence cap")
        if not (self.attribution_flag or self.construct_flag) and self.confidence_cap is not None:
            raise ContractError("confidence cap requires a target/construct flag")
        expected = fingerprint({**self.to_dict(), "binding_fingerprint": ""})
        if self.binding_fingerprint and self.binding_fingerprint != expected:
            raise ContractError("target/assay binding fingerprint drift")
        object.__setattr__(self, "binding_fingerprint", expected)

    def binds(self, candidate: ExtractionCandidate) -> bool:
        fields = (
            self.candidate_key == candidate.content_key,
            self.assay_method == candidate.assay_method,
            self.assay_observable == candidate.assay_observable,
            self.outcome == candidate.outcome,
            self.source_relation == candidate.relation,
            self.source_outcome == candidate.source_outcome,
            self.value == candidate.value,
            self.units == candidate.units,
            self.threshold_value == candidate.threshold_value,
            self.threshold_comparator == candidate.threshold_comparator,
        )
        return all(fields)


def _binding(
    candidate: ExtractionCandidate,
    domain: DomainTarget,
    constructs: tuple[Construct, ...],
    *,
    attribution_unverified: bool,
) -> TargetAssayBinding:
    spans = [
        check_construct_span(construct, domain)
        for construct in constructs
        if construct.accession == domain.accession
    ]
    bad_span = next((span for span in spans if not span.spans_domain), None)
    attribution_flag = FLAG_DOMAIN_ATTRIBUTION_UNVERIFIED if attribution_unverified else None
    flags = [attribution_flag, None if bad_span is None else bad_span.flag]
    present = [flag for flag in flags if flag is not None]
    return TargetAssayBinding(
        candidate_key=candidate.content_key,
        target_domain_id=domain.target_domain_id,
        target_sequence=domain.domain_sequence,
        assay_method=candidate.assay_method,
        assay_observable=candidate.assay_observable,
        outcome=candidate.outcome,
        source_relation=candidate.relation,
        source_outcome=candidate.source_outcome,
        value=candidate.value,
        units=candidate.units,
        threshold_value=candidate.threshold_value,
        threshold_comparator=candidate.threshold_comparator,
        attribution_flag=attribution_flag,
        construct_flag=None if bad_span is None else bad_span.flag,
        confidence_cap=FLAG_CONFIDENCE_CAP if present else None,
    )


def resolve_target_assay(
    candidate: ExtractionCandidate,
    seed: TargetSeed,
    *,
    organism: str | None = None,
    target_domain_id: str | None = None,
    constructs: tuple[Construct, ...] = (),
) -> tuple[TargetAssayBinding, ...]:
    """Resolve without guessing protein, domain or construct attribution.

    Multiple domains fan out only with the established unverified-attribution
    token and cap. An exact supplied domain ID is matched against the curated
    architecture; an unknown ID is an error rather than a free-form boundary.
    """
    curated = resolve(candidate.protein, organism, seed=seed)
    attribution = _attribute(curated, candidate.assay_method)
    domains = attribution.domains
    if target_domain_id is not None:
        selected = [domain for domain in curated if domain.target_domain_id == target_domain_id]
        if len(selected) != 1:
            raise ContractError("source target domain is absent or ambiguous in curated architecture")
        if not attribution.flagged and [domain.target_domain_id for domain in domains] != [target_domain_id]:
            raise ContractError("source assay domain and supplied curated domain contradict one another")
        # An explicit curated selection is permitted for unresolved prose, but
        # retains the established unverified-attribution flag and cap.
        domains = (selected[0],)
    return tuple(
        _binding(
            candidate, domain, constructs,
            attribution_unverified=attribution.flagged,
        )
        for domain in sorted(domains, key=lambda item: item.start)
    )


def validate_target_bindings(
    candidate: ExtractionCandidate,
    bindings: tuple[TargetAssayBinding, ...],
    seed: TargetSeed,
    resolution: TargetResolutionContext,
) -> None:
    """Require exact canonical assay, organism, domain and construct attribution."""
    expected = resolution.resolve(candidate, seed)
    supplied = {binding.target_domain_id: binding for binding in bindings}
    if (
        not bindings
        or len(supplied) != len(bindings)
        or len(bindings) != len(expected)
        or set(supplied) != {binding.target_domain_id for binding in expected}
        or any(
            supplied[binding.target_domain_id] != binding
            for binding in expected
        )
    ):
        raise ContractError(
            "imported target/assay bindings differ from canonical source attribution",
        )


def resolve_domain_identity(
    target_domain_id: str,
    target_sequence: str,
    seed: TargetSeed,
) -> DomainTarget:
    """Resolve a domain ID without guessing or accepting free-form sequences."""
    matches = [domain for domain in seed.records if domain.target_domain_id == target_domain_id]
    if len(matches) != 1 or matches[0].domain_sequence != target_sequence:
        raise ContractError("target domain identity/sequence is absent from the curated seed")
    return matches[0]


__all__ = [
    "TargetAssayBinding", "TargetResolutionContext", "resolve_domain_identity",
    "resolve_target_assay", "validate_target_bindings",
]
