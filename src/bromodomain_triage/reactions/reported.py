"""Verify reviewed article records against their pinned source documents."""

from collections import Counter
from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path

from bromodomain_triage.literature.admission import iso_week
from bromodomain_triage.literature.citations import EuropePMCRetractionAdapter
from bromodomain_triage.literature.models import ReviewBudget, SourceDocument, normalize_doi
from bromodomain_triage.literature.queue import ReviewQueue

from .adapters import CorpusRecord
from .models import Licence, SourceManifest
from .sources import admit_source


@dataclass(frozen=True)
class ReportedInput:
    manifest: SourceManifest
    content: bytes
    records: tuple[CorpusRecord, ...]

    def __post_init__(self) -> None:
        outcome = admit_source(self.manifest, self.content)
        if outcome.status != "admitted":
            raise ValueError(f"{outcome.status}: {outcome.reason}")
        source_ids = set()
        for record in self.records:
            fields = record.fields
            if (record.record_type != "reported" or record.source != self.manifest.source
                    or record.licence != self.manifest.licence
                    or fields.get("source_content_sha256") != self.manifest.sha256
                    or fields.get("evidence_kind") not in {"experimental_procedure", "reported_scheme"}
                    or not all(isinstance(value, str) and value.strip() for value in (
                        record.source_record_id, record.source_location, fields.get("reviewer"),
                        fields.get("source_snapshot_fingerprint"), fields.get("retraction_check_fingerprint"),
                        fields.get("paper_admission_id"),
                    ))):
                raise ValueError(f"reviewed record is missing source provenance: {record.source_record_id}")
            if record.source_record_id in source_ids:
                raise ValueError(f"duplicate reviewed source record: {record.source_record_id}")
            source_ids.add(record.source_record_id)


def _input_file(root: Path, name: str) -> Path:
    relative = Path(name)
    path = (root / relative).resolve()
    if relative.is_absolute() or not path.is_relative_to(root):
        raise ValueError("reviewed evidence must be within its input directory")
    return path


def _verify_supplement(group: ReportedInput, source: SourceDocument, evidence: dict, root: Path) -> None:
    raw = _input_file(root, evidence["component_metadata_file"]).read_bytes()
    if sha256(raw).hexdigest() != evidence["component_metadata_sha256"]:
        raise ValueError("reviewed supplement metadata digest mismatch")
    metadata = json.loads(raw)
    files = [file for file in metadata["files"] if file["download_url"] == group.manifest.source_uri]
    doi = normalize_doi(metadata["doi"])
    if (f"https://doi.org/{source.doi}" not in metadata["references"]
            or len(files) != 1 or files[0]["size"] != len(group.content)
            or metadata["license"]["name"] != group.manifest.licence.token
            or metadata["license"]["url"] != group.manifest.licence.terms
            or any(row.fields.get("source_component_doi") != doi for row in group.records)):
        raise ValueError("reviewed supplement does not bind the admitted paper and source file")


def _verify_review(groups: tuple[ReportedInput, ...], review: Path) -> None:
    root = review.parent.resolve()
    evidence = json.loads(review.read_bytes())
    queue = _input_file(root, evidence["queue_file"])
    if sha256(queue.read_bytes()).hexdigest() != evidence["queue_sha256"]:
        raise ValueError("review queue digest mismatch")
    admissions = {
        event.event_id: event for event in ReviewQueue(queue).state().admissions.values()
        if event.logical_payload["status"] == "admitted"
    }
    weeks = Counter(iso_week(event.recorded_at) for event in admissions.values())
    if (any(event.logical_payload["iso_week"] != iso_week(event.recorded_at) for event in admissions.values())
            or any(count > ReviewBudget().papers_per_iso_week for count in weeks.values())):
        raise ValueError("review queue exceeds the shared weekly paper budget")

    contents = {group.manifest.sha256: group.content for group in groups}
    for group in groups:
        manifest = group.manifest
        witness = evidence["sources"].get(manifest.fingerprint)
        if witness is None:
            raise ValueError("missing reviewed source witness")
        source = SourceDocument.from_dict(json.loads(_input_file(root, witness["snapshot_file"]).read_bytes()))
        if source.content_sha256 not in contents or len(contents[source.content_sha256]) != source.byte_count:
            raise ValueError("reviewed source snapshot does not match pinned content")
        if manifest.source == "acs_figshare":
            _verify_supplement(group, source, witness, root)
            snapshot_fingerprint = manifest.fingerprint
        else:
            if (source.content_sha256, source.retrieval.source_uri, source.retrieval.licence,
                source.retrieval.terms, source.version, source.retrieval.retrieved_at) != (
                    manifest.sha256, manifest.source_uri, manifest.licence.token, manifest.licence.terms,
                    manifest.revision, manifest.retrieved_at,
            ):
                raise ValueError("reviewed source snapshot does not match its manifest")
            snapshot_fingerprint = source.snapshot_fingerprint

        retraction_response = _input_file(root, witness["retraction_response_file"]).read_bytes()
        check = EuropePMCRetractionAdapter().check_cached(
            source, retraction_response, checked_at=witness["checked_at"], endpoint=witness["endpoint"],
        )
        for row in group.records:
            fields = row.fields
            admission = admissions.get(fields["paper_admission_id"])
            if (admission is None or admission.publication_id != source.doi
                    or normalize_doi(fields["publication_id"]) != source.doi
                    or fields["source_snapshot_fingerprint"] != snapshot_fingerprint):
                raise ValueError(f"unverified paper admission or source snapshot: {row.source_record_id}")
            if not check.publication_eligible or check.check_fingerprint != fields["retraction_check_fingerprint"]:
                raise ValueError(f"unverified retraction check: {row.source_record_id}")


def load_reported_inputs(path: Path, *, review: Path) -> tuple[ReportedInput, ...]:
    """Load reviewed transcriptions only with their source and admission evidence."""
    root = path.parent.resolve()
    result = []
    for group in json.loads(path.read_bytes()):
        raw_manifest = group["manifest"]
        manifest = SourceManifest(**(raw_manifest | {"licence": Licence(**raw_manifest["licence"])}))
        content = _input_file(root, group["content_file"])
        records = tuple(CorpusRecord(**(row | {"licence": Licence(**row["licence"])})) for row in group["records"])
        result.append(ReportedInput(manifest, content.read_bytes(), records))
    groups = tuple(result)
    _verify_review(groups, review)
    return groups
