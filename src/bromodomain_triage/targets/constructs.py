"""Assayed-construct registry and construct-vs-domain span checking.

The construct registry (``data/targets/constructs.json``) records assayed
construct boundaries from sources *separately* from the annotated domain
boundaries of the seed table, linked by UniProt accession (spec:
"Construct versus domain"). The registry ships empty — sources register
their constructs as the workflow ingests them.

:func:`check_construct_span` compares a construct against one curated
domain: a construct that does not fully span the annotated domain is
flagged ``construct_does_not_span_domain`` (spec scenario: construct
220-400 vs domain 206-317 is flagged because residues 206-219 of the
annotated domain are missing).
"""

from __future__ import annotations

import json
import os
import tempfile
from dataclasses import dataclass
from pathlib import Path

from .model import DomainTarget, TARGET_DOMAIN_ID_RE

#: Default committed location of the construct registry.
DEFAULT_CONSTRUCTS_PATH = Path("data/targets/constructs.json")

#: Canonical infra_note token (spec scenario "Truncated construct is
#: flagged").
FLAG_CONSTRUCT_DOES_NOT_SPAN_DOMAIN = "construct_does_not_span_domain"

#: On-disk schema version of the registry document.
CONSTRUCTS_SCHEMA_VERSION = 1


@dataclass(frozen=True)
class Construct:
    """An assayed construct's own boundaries, linked by accession.

    - ``construct_id``: source-assigned label (e.g. a ChEMBL assay
      identifier, a PDB chain, an internal construct code).
    - ``accession``: UniProt accession of the parent protein the source
      reports (curation does not re-derive it).
    - ``start`` / ``end``: 1-based inclusive construct boundaries on the
      parent-protein sequence, as reported by the source.
    - ``source``: provenance of the boundary report.
    - ``notes``: free text from curation (optional).
    """

    construct_id: str
    accession: str
    start: int
    end: int
    source: str
    notes: str = ""

    def __post_init__(self) -> None:
        if (
            not TARGET_DOMAIN_ID_RE.match(f"{self.accession}:{self.start}-{self.end}")
            or not (1 <= self.start <= self.end)
        ):
            raise ValueError(
                f"invalid construct identity {self.accession!r}:{self.start}-{self.end}"
                " (expected UniProt accession and 1 <= start <= end)"
            )
        if not (self.construct_id and self.construct_id.strip()):
            raise ValueError("construct_id must be a non-empty string")
        if not (self.source and self.source.strip()):
            raise ValueError("source must be a non-empty string")

    def to_dict(self) -> dict:
        return {
            "construct_id": self.construct_id,
            "accession": self.accession,
            "start": self.start,
            "end": self.end,
            "source": self.source,
            "notes": self.notes,
        }

    @classmethod
    def from_dict(cls, record: dict) -> Construct:
        return cls(
            construct_id=record["construct_id"],
            accession=record["accession"],
            start=int(record["start"]),
            end=int(record["end"]),
            source=record["source"],
            notes=record.get("notes", ""),
        )


def load_constructs(path: str | Path = DEFAULT_CONSTRUCTS_PATH) -> list[Construct]:
    """Load the construct registry (must exist; initialise an empty one
    with :func:`write_constructs`)."""
    with open(path, encoding="utf-8") as handle:
        document = json.load(handle)
    if document.get("schema_version") != CONSTRUCTS_SCHEMA_VERSION:
        raise ValueError(
            f"construct registry schema_version"
            f" {document.get('schema_version')!r} not supported by this"
            f" reader ({CONSTRUCTS_SCHEMA_VERSION})"
        )
    return [Construct.from_dict(record) for record in document["constructs"]]


def write_constructs(constructs: list[Construct], path: str | Path) -> None:
    """Write the registry document atomically.

    The document is serialised to a temporary file in the target directory
    and ``os.replace``d over the target, so an interrupted write never
    truncates the committed registry, and a failed write leaves no
    temporary file behind (review round 1, finding F5). The temporary
    file (created 0600 by ``tempfile.mkstemp``) is normalised to 0644 —
    the committed file's mode in git — before replacing, so a write never
    leaves the registry unreadable to other uids (review round 4,
    finding J2).
    """
    document = {
        "schema_version": CONSTRUCTS_SCHEMA_VERSION,
        "note": "assayed construct boundaries recorded separately from"
        " annotated domain boundaries, linked by accession; span checks are"
        " computed against the curated seed at curation time",
        "constructs": [construct.to_dict() for construct in constructs],
    }
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(
        dir=path.parent, prefix=f"{path.name}.", suffix=".tmp"
    )
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            json.dump(document, handle, indent=1, sort_keys=False)
            handle.write("\n")
        # mkstemp creates the file 0600 and os.replace preserves the
        # mode; chmod before replacing (review round 4, finding J2).
        os.chmod(tmp_name, 0o644)
        os.replace(tmp_name, path)
    except BaseException:
        try:
            os.unlink(tmp_name)
        except OSError:
            pass
        raise


def register_construct(
    construct: Construct, path: str | Path = DEFAULT_CONSTRUCTS_PATH
) -> None:
    """Append a construct to the registry; its id must be unique."""
    constructs = load_constructs(path)
    if any(existing.construct_id == construct.construct_id for existing in constructs):
        raise ValueError(
            f"construct_id {construct.construct_id!r} is already registered"
        )
    write_constructs([*constructs, construct], path)


@dataclass(frozen=True)
class SpanCheck:
    """Outcome of a construct-vs-domain span check; a :class:`FlagCarrier`.

    ``missing_before``/``missing_after`` count the annotated-domain
    residues not covered by the construct at the N- and C-terminus; the
    check is flagged when either is non-zero.
    """

    construct_id: str
    target_domain_id: str
    spans_domain: bool
    missing_before: int
    missing_after: int
    flag: str | None
    confidence_text: str


def check_construct_span(construct: Construct, domain: DomainTarget) -> SpanCheck:
    """Flag a construct that does not span its annotated domain.

    A construct *spans* the domain when ``construct.start <= domain.start``
    and ``construct.end >= domain.end`` so every annotated-domain residue
    is covered. Otherwise the check carries
    ``construct_does_not_span_domain`` and confidence guidance naming the
    missing residue ranges (spec scenario).
    """
    if construct.accession != domain.accession:
        raise ValueError(
            f"construct {construct.construct_id!r} on {construct.accession}"
            f" cannot be checked against domain {domain.target_domain_id!r}"
        )
    # Missing counts are relative to the annotated domain only; a construct
    # extending past either terminus of the domain simply has extra
    # residues. Both counts (and the reported ranges) are clipped to the
    # domain span: a construct that does not overlap the domain at all is
    # missing the WHOLE domain on one side, never more (review round 1,
    # finding F4).
    domain_length = domain.end - domain.start + 1
    missing_before = min(max(0, construct.start - domain.start), domain_length)
    missing_after = min(max(0, domain.end - construct.end), domain_length)
    spans = missing_before == 0 and missing_after == 0
    if spans:
        return SpanCheck(
            construct_id=construct.construct_id,
            target_domain_id=domain.target_domain_id,
            spans_domain=True,
            missing_before=0,
            missing_after=0,
            flag=None,
            confidence_text="",
        )
    missing_parts: list[str] = []
    if missing_before:
        # Clip the gap range to the domain span (finding F4): a construct
        # starting after the domain has the whole domain missing N-terminally.
        missing_parts.append(
            f"residues {domain.start}-{min(construct.start - 1, domain.end)}"
            f" ({missing_before} N-terminal)"
        )
    if missing_after:
        missing_parts.append(
            f"residues {max(construct.end + 1, domain.start)}-{domain.end}"
            f" ({missing_after} C-terminal)"
        )
    confidence_text = (
        f"{FLAG_CONSTRUCT_DOES_NOT_SPAN_DOMAIN}: construct"
        f" {construct.construct_id} spans {construct.accession}:"
        f"{construct.start}-{construct.end} and therefore misses "
        + " and ".join(missing_parts)
        + f" of the annotated domain {domain.target_domain_id}; the"
        " measurement may not reflect the intact domain"
    )
    return SpanCheck(
        construct_id=construct.construct_id,
        target_domain_id=domain.target_domain_id,
        spans_domain=False,
        missing_before=missing_before,
        missing_after=missing_after,
        flag=FLAG_CONSTRUCT_DOES_NOT_SPAN_DOMAIN,
        confidence_text=confidence_text,
    )
