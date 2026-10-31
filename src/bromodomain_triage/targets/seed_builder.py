"""Online seed builder for the curated bromodomain target table.

This module is the ONLY network-touching entry point of the
``target-curation`` capability (design decision 1). It regenerates
``data/targets/targets_seed.json`` from the primary sources named in the
spec — UniProt REST (reviewed entries; identity, sequence, gene names) and
the InterPro API (entry IPR001487, integrating Pfam PF00439; domain
boundaries) — and records per-record provenance (source databases +
retrieval date). All normal operations read the committed seed offline;
refreshing it is an explicit, reviewable event.

Run::

    python -m bromodomain_triage.targets.seed_builder \
        --output data/targets/targets_seed.json

Critical rule (design decision 2): the spec scenario anchors are
owner-supplied acceptance values — Q5A4W8 (CaBdf1) MUST yield boundaries
206-317 and 383-494 from the primary sources. If live data contradicts an
anchor the builder raises :class:`AnchorMismatchError` and does NOT write
the seed file; the mismatch must be reported, not silently edited away.

Write safety (review round 3, finding H1): every seed write is atomic
(temporary file in the output directory + ``os.replace``, the same
pattern as :func:`bromodomain_triage.targets.constructs.write_constructs`),
so an interrupted or disk-full write never truncates the committed,
versioned seed. If live counts deviate from the proposal/task expectation
the run is DEGRADED: the document is written to a side path only
(``targets_seed.degraded.json`` — the output path with ``.degraded``
inserted before the suffix) and the exit code is 3, so a degraded run can
never silently replace the authoritative seed.

Seed contents (proposal/tasks): the 43 reviewed human bromodomain proteins
(59 domain occurrences), plus the fungal targets Q5A4W8 (CaBdf1,
*C. albicans*), A0AAW0VEM6 (*C. auris* orthologue) and P35817
(*S. cerevisiae* Bdf1). Observed primary-source state at first build
(2026-10-31): 43 human proteins / 59 domains (UniProt keyword+IPR-xref
union; KMT2B Q9UMN6 matches IPR001487 but lacks the UniProt xref), fungal
records Q5A4W8 2, A0AAW0VEM6 2, P35817 2 → 65 records total.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import date, datetime, timezone
from pathlib import Path

from .model import DomainTarget
from .seed import DEFAULT_SEED_PATH, SEED_SCHEMA_VERSION

UNIPROT_REST = "https://rest.uniprot.org/uniprotkb"
INTERPRO_API = "https://www.ebi.ac.uk/interpro/api"

#: InterPro bromodomain entry; integrates the Pfam PF00439 bromodomain
#: signature (the two sources the spec names for boundary annotation).
INTERPRO_BROMODOMAIN = "IPR001487"
PFAM_BROMODOMAIN = "PF00439"

HUMAN_TAXID = 9606

#: Reviewed human bromodomain proteins. The UniProt InterPro-xref index
#: misses at least one IPR001487-matched reviewed entry (KMT2B/Q9UMN6 at
#: 2026-10-31), so the protein list is the UNION of both queries; domain
#: boundaries always come from the InterPro side.
_UNIPROT_HUMAN_QUERIES = (
    "(organism_id:{taxid}) AND (reviewed:true) AND (xref:interpro-{ipr})",
    '(organism_id:{taxid}) AND (reviewed:true) AND (keyword:"Bromodomain")',
)

#: Fungal targets seeded in addition to the human panel (proposal).
FUNGAL_ACCESSIONS = (
    "Q5A4W8",      # CaBdf1, Candida albicans
    "A0AAW0VEM6",  # Candidozyma (Candida) auris orthologue
    "P35817",      # Bdf1p, Saccharomyces cerevisiae
)

#: Spec scenario anchors (normative acceptance values; design decision 2).
SCENARIO_ANCHORS: dict[str, list[tuple[int, int]]] = {
    "Q5A4W8": [(206, 317), (383, 494)],
}

#: Expectations from the proposal/tasks — 43 reviewed human proteins / 59
#: human domains, plus the proposal-mandated fungal targets Q5A4W8,
#: A0AAW0VEM6 and P35817 (3 proteins, two domain occurrences each at the
#: 2026-10-31 first build); deviations are reported, never edited. The
#: fungal counts MUST be part of the gate: a fungal accession dropped
#: after a deterministic 404/204 "no match" answer leaves the human
#: counts unchanged, so a human-only gate would let a lossy seed replace
#: the authoritative one with exit code 0 (review round 4, finding J1).
EXPECTED_COUNTS = {
    "human_proteins": 43,
    "human_domains": 59,
    "fungal_proteins": 3,
    "fungal_domains": 6,
}

_USER_AGENT = "bromodomain-triage-target-curation/0.1"
_TIMEOUT_S = 60
_RETRIES = 4


class SeedBuildError(RuntimeError):
    """A primary source could not be fetched or parsed as expected."""


class AnchorMismatchError(SeedBuildError):
    """Live primary-source data contradicts a spec scenario anchor.

    This HALTS the build: the mismatch (accession, expected vs observed
    values, source endpoint, retrieval date) must be reported, and neither
    the spec nor the data may be silently edited (design decision 2).
    """


class NoMatchError(SeedBuildError):
    """The primary source deterministically reports "no match" (HTTP 404
    or 204).

    Unlike a transport failure this is a legitimate answer — the resource
    (e.g. an InterPro entry↔protein association) does not exist — so
    callers may treat it as an empty result. A transport failure must
    NEVER be downgraded to "no match": a partial InterPro outage would
    otherwise silently drop proteins from the authoritative seed (review
    round 1, finding F2).
    """


def _fetch_json(url: str) -> dict:
    """GET a JSON document with retries (InterPro 500s are transient).

    HTTP 404 / 204 raises :class:`NoMatchError` immediately (never
    retried — the answer is deterministic). Transport failures
    (URLError/timeouts, 5xx after retries, malformed bodies) raise
    :class:`SeedBuildError`.
    """
    last: Exception | None = None
    for attempt in range(_RETRIES):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": _USER_AGENT})
            with urllib.request.urlopen(req, timeout=_TIMEOUT_S) as response:
                if response.status == 204:  # No Content: a "no match" answer
                    raise NoMatchError(f"no match at {url} (HTTP 204)")
                body = response.read()
            if not body:
                raise SeedBuildError(f"empty response body from {url}")
            return json.loads(body)
        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                raise NoMatchError(f"no match at {url} (HTTP 404)") from exc
            last = exc  # transient 5xx: retry like any transport failure
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError) as exc:
            last = exc
        time.sleep(1.5 * (attempt + 1))
    raise SeedBuildError(f"failed to fetch {url}: {last}") from last


def fetch_human_accessions() -> list[str]:
    """Primary-source list of reviewed human bromodomain proteins.

    Union of the UniProt reviewed-human queries for the InterPro
    IPR001487 cross-reference and the "Bromodomain" keyword (the xref
    index alone misses reviewed IPR001487-matched entries).
    """
    accessions: set[str] = set()
    for template in _UNIPROT_HUMAN_QUERIES:
        query = template.format(taxid=HUMAN_TAXID, ipr=INTERPRO_BROMODOMAIN)
        url = (
            f"{UNIPROT_REST}/search?query={urllib.parse.quote(query)}"
            "&format=json&size=500"
        )
        data = _fetch_json(url)
        accessions.update(entry["primaryAccession"] for entry in data.get("results", []))
    return sorted(accessions)


def fetch_uniprot_entry(accession: str) -> dict:
    """Identity fields for one UniProt entry (name, genes, organism, seq)."""
    data = _fetch_json(f"{UNIPROT_REST}/{accession}.json")
    description = data.get("proteinDescription", {})
    protein_name = (
        description.get("recommendedName", {}).get("fullName", {}).get("value")
        # The UniProt REST field is "submissionNames" (review round 1,
        # finding F3: "submittedNames" never matches, so this fallback is
        # the only name source for TrEMBL entries such as A0AAW0VEM6).
        or (description.get("submissionNames") or [{}])[0].get("fullName", {}).get("value")
        or data.get("uniProtkbId")
    )
    gene_names: list[str] = []
    for gene in data.get("genes", []):
        name = (gene.get("geneName") or {}).get("value")
        if name and name not in gene_names:
            gene_names.append(name)
        for synonym in gene.get("synonyms", []):
            value = synonym.get("value")
            if value and value not in gene_names:
                gene_names.append(value)
    # entryType is exactly "UniProtKB reviewed (Swiss-Prot)" or "UniProtKB
    # unreviewed (TrEMBL)"; a substring test would match "reviewed" inside
    # "unreviewed" and misclassify every TrEMBL entry (review round 1,
    # finding F1).
    reviewed = data.get("entryType", "") == "UniProtKB reviewed (Swiss-Prot)"
    return {
        "accession": data["primaryAccession"],
        "protein_name": protein_name,
        "gene_names": gene_names,
        "organism": data["organism"]["scientificName"],
        "sequence": data["sequence"]["value"],
        "reviewed": reviewed,
    }


def fetch_ipr001487_locations(accession: str) -> list[tuple[int, int]]:
    """Bromodomain boundaries from the InterPro IPR001487 entry.

    Boundaries are the IPR001487 ``entry_protein_locations`` fragments of
    the integrated InterPro entry (which integrates Pfam PF00439); each
    fragment must be a single CONTINUOUS segment.
    """
    url = (
        f"{INTERPRO_API}/entry/interpro/{INTERPRO_BROMODOMAIN}"
        f"/protein/uniprot/{accession}"
    )
    try:
        data = _fetch_json(url)
    except NoMatchError:
        # A deterministic "no match" (HTTP 404/204): some proteins in the
        # keyword query have no IPR001487 association. ONLY this answer may
        # be read as an empty location list — transport failures propagate
        # as SeedBuildError so an InterPro outage can never masquerade as
        # "this protein has no bromodomain" (review round 1, finding F2).
        return []
    locations: list[tuple[int, int]] = []
    for protein in data.get("proteins", []):
        for location in protein.get("entry_protein_locations", []):
            fragments = location.get("fragments", [])
            for fragment in fragments:
                if fragment.get("dc-status") != "CONTINUOUS":
                    raise SeedBuildError(
                        f"{accession}: non-continuous {INTERPRO_BROMODOMAIN}"
                        f" fragment {fragment!r}; discontinuous bromodomains"
                        " are out of scope"
                    )
                locations.append((int(fragment["start"]), int(fragment["end"])))
    return sorted(set(locations))


def _build_records(
    accessions: list[str], retrieval_date: str
) -> tuple[list[DomainTarget], list[str]]:
    """Build (and validate) one DomainTarget per annotated domain occurrence."""
    records: list[DomainTarget] = []
    warnings: list[str] = []
    for accession in accessions:
        entry = fetch_uniprot_entry(accession)
        locations = fetch_ipr001487_locations(accession)
        if not locations:
            warnings.append(
                f"{accession} ({entry['protein_name']}): no {INTERPRO_BROMODOMAIN}"
                " locations — excluded from the seed"
            )
            continue
        sequence = entry["sequence"]
        review_state = "reviewed" if entry["reviewed"] else "unreviewed (TrEMBL)"
        source = (
            f"UniProt REST {UNIPROT_REST} {review_state} entry (accession,"
            " names, organism, sequence); boundaries from InterPro API entry"
            f" {INTERPRO_BROMODOMAIN} (integrates Pfam {PFAM_BROMODOMAIN})"
        )
        for start, end in locations:
            domain_sequence = sequence[start - 1 : end]
            record = DomainTarget(
                accession=accession,
                start=start,
                end=end,
                domain_sequence=domain_sequence,
                organism=entry["organism"],
                protein_name=entry["protein_name"],
                interpro_match_id=INTERPRO_BROMODOMAIN,
                source=source,
                retrieved_at=retrieval_date,
                gene_names=tuple(entry["gene_names"]),
            )
            records.append(record)
        time.sleep(0.15)  # politeness toward the public APIs
    records.sort(key=lambda r: (r.accession, r.start, r.end))
    return records, warnings


def verify_scenario_anchors(
    records: list[DomainTarget], retrieval_date: str
) -> None:
    """Halt the build if live data contradicts a spec scenario anchor."""
    problems: list[str] = []
    for accession, expected in SCENARIO_ANCHORS.items():
        observed = sorted(
            (r.start, r.end) for r in records if r.accession == accession
        )
        if observed != sorted(expected):
            problems.append(
                f"- {accession}: expected domains "
                + ", ".join(f"{s}-{e}" for s, e in sorted(expected))
                + "; observed "
                + (", ".join(f"{s}-{e}" for s, e in observed) or "no records")
                + f" (InterPro API entry/interpro/{INTERPRO_BROMODOMAIN}/"
                f"protein/uniprot/{accession}, retrieved {retrieval_date})"
            )
    if problems:
        lines = "\n".join(problems)
        raise AnchorMismatchError(
            "Live primary-source data contradicts a spec scenario anchor"
            " (design decision 2 — HALT and report; do not edit the spec or"
            f" the data):\n{lines}"
        )


def build_seed(retrieval_date: str | None = None) -> tuple[dict, list[str]]:
    """Fetch and assemble the seed document (online).

    Returns ``(seed_document, warnings)``. Raises
    :class:`AnchorMismatchError` — without producing a document — if a spec
    scenario anchor is contradicted by live data.
    """
    retrieval_date = retrieval_date or date.today().isoformat()
    built_at = datetime.now(timezone.utc).isoformat()

    human_accessions = fetch_human_accessions()
    all_accessions = sorted(set(human_accessions) | set(FUNGAL_ACCESSIONS))
    records, warnings = _build_records(all_accessions, retrieval_date)

    verify_scenario_anchors(records, retrieval_date)

    human_records = [
        r for r in records if r.accession in set(human_accessions)
    ]
    fungal_records = [
        r for r in records if r.accession in set(FUNGAL_ACCESSIONS)
    ]
    human_proteins = len({r.accession for r in human_records})
    counts = {
        "human_proteins": human_proteins,
        "human_domains": len(human_records),
        "fungal_proteins": len({r.accession for r in fungal_records}),
        "fungal_domains": len(fungal_records),
        "total_proteins": len({r.accession for r in records}),
        "total_domains": len(records),
    }
    deviations = [
        f"{key} {counts[key]} (expected {expected})"
        for key, expected in EXPECTED_COUNTS.items()
        if counts[key] != expected
    ]
    if deviations:
        warnings.append(
            "live counts differ from the proposal/task expectation: "
            + "; ".join(deviations)
            + f" on {retrieval_date} — annotation drift; report this"
            " deviation"
        )

    seed = {
        "schema_version": SEED_SCHEMA_VERSION,
        "built_at": built_at,
        "retrieval_date": retrieval_date,
        "builder": "bromodomain_triage.targets.seed_builder",
        "sources": [
            {
                "name": "UniProt REST API",
                "url": UNIPROT_REST,
                "accessed": retrieval_date,
                "queries": [
                    q.format(taxid=HUMAN_TAXID, ipr=INTERPRO_BROMODOMAIN)
                    for q in _UNIPROT_HUMAN_QUERIES
                ]
                + [f"entry {{{', '.join(FUNGAL_ACCESSIONS)}}}"],
                "note": "reviewed human bromodomain proteins plus fungal"
                " targets; identity, names, organism, sequences",
            },
            {
                "name": "InterPro API",
                "url": f"{INTERPRO_API}/entry/interpro/{INTERPRO_BROMODOMAIN}"
                "/protein/uniprot/{accession}",
                "accessed": retrieval_date,
                "note": "bromodomain boundaries (IPR001487, integrating Pfam"
                f" {PFAM_BROMODOMAIN}); one fragment per domain occurrence",
            },
        ],
        "counts": counts,
        "records": [record.to_dict() for record in records],
    }
    return seed, warnings


def _degraded_path(output: Path) -> Path:
    """Side path for a degraded seed document: ``seed.json`` →
    ``seed.degraded.json``.

    The degraded table is preserved for review BESIDE the authoritative
    seed, never over it (review round 3, finding H1).
    """
    return output.with_stem(f"{output.stem}.degraded")


def _write_seed_document(seed: dict, path: Path) -> None:
    """Serialise a seed document to ``path`` atomically.

    The document is written to a temporary file in the target directory
    and ``os.replace``d over the target (the same pattern as
    :func:`bromodomain_triage.targets.constructs.write_constructs`), so
    an interrupted or disk-full write never truncates the committed,
    versioned seed, and a failed write leaves no temporary file behind
    (review round 3, finding H1). The temporary file (created 0600 by
    ``tempfile.mkstemp``) is normalised to 0644 — the committed file's
    mode in git — before replacing, so a refresh never leaves the seed
    unreadable to other uids (CI, shared checkout, service users; review
    round 4, finding J2).
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(
        dir=path.parent, prefix=f"{path.name}.", suffix=".tmp"
    )
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            json.dump(seed, handle, indent=1, sort_keys=False)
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


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--output",
        default=str(DEFAULT_SEED_PATH),
        help="seed JSON path (default: data/targets/targets_seed.json)",
    )
    args = parser.parse_args(argv)
    try:
        seed, warnings = build_seed()
    except AnchorMismatchError as exc:
        print(f"SEED BUILD HALTED\n{exc}", file=sys.stderr)
        return 2
    except SeedBuildError as exc:
        # Source fetch/parse failure (e.g. an InterPro outage after
        # retries): halt without writing the seed (review round 1, F2).
        print(f"SEED BUILD FAILED\n{exc}", file=sys.stderr)
        return 1
    for warning in warnings:
        print(f"WARNING: {warning}", file=sys.stderr)
    output = Path(args.output)
    counts = seed["counts"]
    # Every expected count gates — human AND fungal (review round 4,
    # finding J1): a fungal accession dropped after a 404/204 "no match"
    # leaves the human counts unchanged, but the run is still degraded.
    counts_ok = all(
        counts[key] == expected for key, expected in EXPECTED_COUNTS.items()
    )
    # A degraded table (live counts deviate from the proposal/task
    # expectation) is preserved for review at a SIDE path only — the
    # committed authoritative seed is never overwritten by a degraded
    # run (review round 3, finding H1).
    target = output if counts_ok else _degraded_path(output)
    _write_seed_document(seed, target)
    print(
        f"seed written to {target}: {counts['total_proteins']} proteins,"
        f" {counts['total_domains']} domain records"
        f" (human {counts['human_proteins']}/{counts['human_domains']},"
        f" fungal {counts['fungal_proteins']}/{counts['fungal_domains']}),"
        f" retrieved {seed['retrieval_date']}"
    )
    if not counts_ok:
        # The degraded table is written for review, but automation must
        # not accept it as success (review round 1, finding F2).
        print(
            "SEED BUILD DEGRADED: live counts deviate from the"
            f" proposal/task expectation {EXPECTED_COUNTS}; exit code 3"
            f" (degraded document written to {target}; the seed at"
            f" {output} was NOT modified)",
            file=sys.stderr,
        )
        return 3
    return 0


if __name__ == "__main__":
    sys.exit(main())
