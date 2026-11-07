"""Versioned FAMSA family alignment and separate whole-domain NW context."""

from __future__ import annotations

import math
import statistics
from importlib.metadata import version
from pathlib import Path
from typing import Iterable

from Bio import Align  # imported as part of the pinned Biopython dependency check
from pyfamsa import Aligner, Sequence
from bromodomain_triage.targets.model import DomainTarget
from bromodomain_triage.targets.seed import load_seed

from .artefacts import (
    FAMILY_ALIGNMENT_RULE_VERSION,
    WHOLE_DOMAIN_RULE_VERSION,
    atomic_write_text,
    canonical_json,
    sha256_text,
    validate_family_alignment,
    write_json,
)
from .errors import AlignmentError, ArtefactValidationError

# Biopython's Alignment writer/reader support is intentionally imported; no
# external MAFFT/MUSCLE executable is required or consulted.
_BIO_ALIGN_IO = Align.Alignment

MATCH_SCORE = 2
MISMATCH_SCORE = -1
GAP_SCORE = -2
EXPECTED_ANCHORS = {
    ("Q5A4W8:206-317", "Q5A4W8:383-494"): (41, 108, 0.38),
    ("Q5A4W8:206-317", "A0AAW0VEM6:130-241"): (83, 112, 0.74),
    ("Q5A4W8:383-494", "A0AAW0VEM6:299-410"): (90, 112, 0.80),
}
SOURCE_REPORTED_HUMAN_MEDIAN_RANGE = (0.32, 0.36)
SOURCE_REPORTED_HUMAN_BEST_RANGE = (0.44, 0.55)


def _input_digest(records: Iterable[DomainTarget]) -> str:
    payload = [
        {"target_domain_id": r.target_domain_id, "domain_sequence": r.domain_sequence}
        for r in records
    ]
    return sha256_text(canonical_json({"inputs": payload}))


def build_family_alignment(records: Iterable[DomainTarget]) -> dict:
    """Align every curated domain in stable target-domain-id order."""
    records = sorted(records, key=lambda r: r.target_domain_id)
    if not records:
        raise AlignmentError("family alignment requires curated domains")
    ids = [r.target_domain_id for r in records]
    if len(ids) != len(set(ids)):
        raise AlignmentError("family alignment input has duplicate target_domain_ids")
    sequences = [Sequence(r.target_domain_id.encode(), r.domain_sequence.encode()) for r in records]
    try:
        aligned = Aligner().align(sequences)
    except Exception as exc:
        raise AlignmentError(f"FAMSA failed: {exc}") from exc
    by_id = {r.target_domain_id: r for r in records}
    rows = []
    lengths = set()
    for item in aligned:
        target_id = item.id.decode()
        aligned_sequence = item.sequence.decode()
        lengths.add(len(aligned_sequence))
        residue_numbers = []
        next_number = 0
        for symbol in aligned_sequence:
            if symbol == "-":
                residue_numbers.append(None)
            else:
                next_number += 1
                residue_numbers.append(next_number)
        original = by_id[target_id]
        rows.append({
            "target_domain_id": target_id,
            "accession": original.accession,
            "start": original.start,
            "end": original.end,
            "organism": original.organism,
            "domain_sequence": original.domain_sequence,
            "aligned_sequence": aligned_sequence,
            "residue_numbers": residue_numbers,
        })
    rows.sort(key=lambda r: r["target_domain_id"])
    if len(lengths) != 1:
        raise AlignmentError("FAMSA returned inconsistent alignment lengths")
    human_count = sum(r.organism == "Homo sapiens" for r in records)
    document = {
        "schema_version": 1,
        "rule_version": FAMILY_ALIGNMENT_RULE_VERSION,
        "algorithm": "FAMSA",
        "package_versions": {
            "biopython": version("biopython"),
            "pyfamsa": version("pyfamsa"),
        },
        "input_sequence_sha256": _input_digest(records),
        "target_count": len(records),
        "human_reference_count": human_count,
        "fungal_target_count": len(records) - human_count,
        "alignment_length": lengths.pop(),
        "sequences": rows,
    }
    validate_family_alignment(document)
    return document


def build_curated_family_alignment() -> dict:
    """Normative production gate: exactly 59 human plus six fungal domains."""
    document = build_family_alignment(load_seed().records)
    expected = (65, 59, 6)
    actual = (document["target_count"], document["human_reference_count"], document["fungal_target_count"])
    if actual != expected:
        raise AlignmentError(f"curated family count contradiction: expected {expected}, got {actual}")
    return document


def family_fasta(document: dict) -> str:
    validate_family_alignment(document)
    return "".join(
        f">{row['target_domain_id']}\n{row['aligned_sequence']}\n"
        for row in document["sequences"]
    )


def write_family_alignment(document: dict, directory: str | Path = "data/homology") -> None:
    directory = Path(directory)
    write_json(directory / "family_alignment.json", document, validate_family_alignment)
    atomic_write_text(directory / "family_alignment.fasta", family_fasta(document))


def needleman_wunsch(
    source_sequence: str,
    target_sequence: str,
    *,
    source_target_domain_id: str = "source",
    claimed_target_domain_id: str = "target",
) -> dict:
    """Global NW, match +2/mismatch -1/gap -2, diagonal/up/left ties.

    Tie priority is applied only when scores are exactly equal; this is the
    normative convention for raw anchors, not a tunable transfer parameter.
    """
    if not source_sequence or not target_sequence:
        raise AlignmentError("whole-domain context requires two non-empty sequences")
    n, m = len(source_sequence), len(target_sequence)
    score = [[0] * (m + 1) for _ in range(n + 1)]
    trace = [[""] * (m + 1) for _ in range(n + 1)]
    for j in range(1, m + 1):
        score[0][j] = GAP_SCORE * j
        trace[0][j] = "left"
    for i in range(1, n + 1):
        score[i][0] = GAP_SCORE * i
        trace[i][0] = "up"
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            diagonal = score[i - 1][j - 1] + (
                MATCH_SCORE if source_sequence[i - 1] == target_sequence[j - 1] else MISMATCH_SCORE
            )
            candidates = (
                (diagonal, "diag"),
                (score[i - 1][j] + GAP_SCORE, "up"),
                (score[i][j - 1] + GAP_SCORE, "left"),
            )
            best = max(value for value, _ in candidates)
            score[i][j], trace[i][j] = next(
                (value, direction) for value, direction in candidates if value == best
            )
    i, j = n, m
    source_aligned: list[str] = []
    target_aligned: list[str] = []
    while i or j:
        direction = trace[i][j]
        if direction == "diag":
            source_aligned.append(source_sequence[i - 1])
            target_aligned.append(target_sequence[j - 1])
            i -= 1
            j -= 1
        elif direction == "up":
            source_aligned.append(source_sequence[i - 1])
            target_aligned.append("-")
            i -= 1
        elif direction == "left":
            source_aligned.append("-")
            target_aligned.append(target_sequence[j - 1])
            j -= 1
        else:
            raise AlignmentError(f"NW traceback is empty at ({i},{j})")
    source_aligned.reverse()
    target_aligned.reverse()
    comparable = sum(a != "-" and b != "-" for a, b in zip(source_aligned, target_aligned))
    matches = sum(a == b for a, b in zip(source_aligned, target_aligned) if a != "-" and b != "-")
    identity = matches / comparable
    coverage = comparable / max(n, m)
    return {
        "rule_version": WHOLE_DOMAIN_RULE_VERSION,
        "source_target_domain_id": source_target_domain_id,
        "claimed_target_domain_id": claimed_target_domain_id,
        "match_score": MATCH_SCORE,
        "mismatch_score": MISMATCH_SCORE,
        "gap_score": GAP_SCORE,
        "tie_order": ["diag", "up", "left"],
        "source_length": n,
        "target_length": m,
        "match_count": matches,
        "comparable_count": comparable,
        "alignment_length": len(source_aligned),
        "identity": identity,
        "coverage": coverage,
        "source_aligned": "".join(source_aligned),
        "target_aligned": "".join(target_aligned),
    }


def whole_domain_context(source: DomainTarget, target: DomainTarget, source_reported: float | None = None) -> dict:
    computed = needleman_wunsch(
        source.domain_sequence,
        target.domain_sequence,
        source_target_domain_id=source.target_domain_id,
        claimed_target_domain_id=target.target_domain_id,
    )
    return {
        "source": "build-prompt-10" if source_reported is not None else None,
        "source_reported": source_reported,
        "computed": computed,
    }


def build_identity_report(records: Iterable[DomainTarget]) -> dict:
    """Raw anchors and side-by-side computed/prompt-reported distributions."""
    records = sorted(records, key=lambda r: r.target_domain_id)
    by_id = {r.target_domain_id: r for r in records}
    anchors = []
    for (source_id, target_id), (matches, comparable, reported) in EXPECTED_ANCHORS.items():
        context = whole_domain_context(by_id[source_id], by_id[target_id], reported)
        observed = (context["computed"]["match_count"], context["computed"]["comparable_count"])
        if observed != (matches, comparable):
            raise AlignmentError(
                "normative whole-domain anchor mismatch: "
                f"{source_id}/{target_id} expected {matches}/{comparable}, got {observed[0]}/{observed[1]}; "
                "NW parameters must not be changed to fit broader source-reported ranges"
            )
        context["normative_anchor"] = {"expected_matches": matches, "expected_comparable": comparable, "passed": True}
        anchors.append(context)
    human = [r for r in records if r.organism == "Homo sapiens"]
    fungal = [r for r in records if r.organism != "Homo sapiens"]
    if (len(records), len(human), len(fungal)) != (65, 59, 6):
        raise AlignmentError("identity report requires the complete 65-domain curated seed")
    distributions = []
    for fungus in fungal:
        comparisons = [
            needleman_wunsch(
                fungus.domain_sequence, human_domain.domain_sequence,
                source_target_domain_id=fungus.target_domain_id,
                claimed_target_domain_id=human_domain.target_domain_id,
            )
            for human_domain in human
        ]
        identities = [row["identity"] for row in comparisons]
        median = statistics.median(identities)
        best_row = max(comparisons, key=lambda row: (row["identity"], row["claimed_target_domain_id"]))
        distributions.append({
            "source_target_domain_id": fungus.target_domain_id,
            "source_reported_median_range": list(SOURCE_REPORTED_HUMAN_MEDIAN_RANGE),
            "computed_median": median,
            "computed_median_inside_source_reported_range": (
                SOURCE_REPORTED_HUMAN_MEDIAN_RANGE[0] <= median <= SOURCE_REPORTED_HUMAN_MEDIAN_RANGE[1]
            ),
            "source_reported_best_range": list(SOURCE_REPORTED_HUMAN_BEST_RANGE),
            "computed_best": best_row["identity"],
            "computed_best_coverage": best_row["coverage"],
            "computed_best_match_count": best_row["match_count"],
            "computed_best_comparable_count": best_row["comparable_count"],
            "computed_best_source_length": best_row["source_length"],
            "computed_best_target_length": best_row["target_length"],
            "computed_best_human_target_domain_id": best_row["claimed_target_domain_id"],
            "computed_best_inside_source_reported_range": (
                SOURCE_REPORTED_HUMAN_BEST_RANGE[0] <= best_row["identity"] <= SOURCE_REPORTED_HUMAN_BEST_RANGE[1]
            ),
            "human_comparison_count": len(human),
            "note": "Source-reported ranges have no specified original convention; never fitted or substituted into transfer.",
        })
    return {
        "schema_version": 1,
        "rule_version": WHOLE_DOMAIN_RULE_VERSION,
        "anchors": anchors,
        "fungal_to_human_distributions": distributions,
        "source_vs_computed_policy": "side-by-side; discrepancies exposed, not tuned away",
    }


def validate_identity_report(document: dict) -> None:
    if document.get("schema_version") != 1 or document.get("rule_version") != WHOLE_DOMAIN_RULE_VERSION:
        raise ArtefactValidationError("identity report: unsupported schema/rule")
    if len(document.get("anchors", [])) != 3 or not all(
        row.get("normative_anchor", {}).get("passed") for row in document["anchors"]
    ):
        raise ArtefactValidationError("identity report: normative anchors missing or failed")
    if len(document.get("fungal_to_human_distributions", [])) != 6:
        raise ArtefactValidationError("identity report: six fungal distributions required")
    for row in document["anchors"] + document["fungal_to_human_distributions"]:
        if not any(key.startswith("source_reported") for key in row):
            raise ArtefactValidationError("identity report: source-reported context missing")
        if not any(key.startswith("computed") for key in row):
            raise ArtefactValidationError("identity report: computed identity missing")


def write_identity_report(document: dict, path: str | Path = "data/homology/whole_domain_identity_report.json") -> None:
    write_json(path, document, validate_identity_report)
