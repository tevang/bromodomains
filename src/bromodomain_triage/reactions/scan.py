"""Normalize verified local Lowe and ORD files using resumable partitions."""

from __future__ import annotations

from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict, replace
from datetime import datetime, timezone
from hashlib import sha256
from itertools import islice
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic

from rdkit import RDLogger

from bromodomain_triage.orchestration.persistence import sha256_file

from . import _participants, adapters, matching, product_index
from .adapters import AdapterInput, iter_lowe, iter_ord
from .matching import LigandMatcher, ReactionStandardizer, iter_normalized
from .models import SourceManifest
from .product_index import ProductIndex
from .sources import LICENCE_REGISTRY
from .universe import load_universe


IMPLEMENTATION_DIGEST = sha256(b''.join(
    Path(module.__file__).read_bytes() for module in (adapters, matching, _participants, product_index)
) + Path(__file__).read_bytes()).hexdigest()
_SCAN_ARTIFACTS = ("product-index.sqlite", "matches.jsonl", "unclassified-matches.jsonl")


def load_inputs(inventory_path: Path, source_directory: Path):
    inventory = json.loads(inventory_path.read_bytes())
    seen = set()
    for spec in inventory:
        source = spec['source']
        member = spec['member']
        member_path = Path(member)
        if member_path.is_absolute() or '..' in member_path.parts or (source, member) in seen:
            raise ValueError(f'Unsafe or duplicate inventory member: {member}')
        seen.add((source, member))
        if source == 'uspto':
            known_archives = {
                '2001_Sep2016_USPTOapplications_smiles.rsmi': 'lowe-applications.7z',
                '1976_Sep2016_USPTOgrants_smiles.rsmi': 'lowe-grants.7z',
            }
            archive = source_directory / known_archives[member]
            data = source_directory / member
            digest = spec['archive_sha256']
        elif source == 'ord':
            archive = None
            data = source_directory / 'ord-data' / member
            digest = spec['sha256']
        else:
            raise ValueError(f'Unsupported source inventory: {source}')
        retrieved = spec.get('retrieved_at')
        if retrieved is None:
            try:
                retrieved = datetime.fromtimestamp((archive or data).stat().st_mtime, timezone.utc).isoformat()
            except OSError:
                retrieved = 'unavailable'
        manifest = SourceManifest(source, spec['distribution'], spec['revision'], retrieved,
                                  spec['url'], digest, LICENCE_REGISTRY[source], source, True, True)
        yield AdapterInput(manifest, data, archive, member, spec.get('member_sha256'),
                           'Member extracted from the verified Figshare archive' if archive else None)


def make_lowe_partitions(item: AdapterInput, directory: Path, size: int):
    directory = directory / item.member_sha256 / str(size)
    directory.mkdir(parents=True, exist_ok=True)
    parts = []
    with item.path.open('rb') as source:
        header = source.readline()
        offset = 0
        while rows := list(islice(source, size)):
            if any(b'"' in row for row in rows):
                raise ValueError('Quoted input requires whole-file CSV parsing')
            part = directory / f'{offset:07d}.rsmi'
            data = header + b''.join(rows)
            if not part.exists() or part.read_bytes() != data:
                with TemporaryDirectory(dir=directory) as staging:
                    replacement = Path(staging) / part.name
                    replacement.write_bytes(data)
                    replacement.replace(part)
            parts.append((replace(item, path=part, member_sha256=sha256(data).hexdigest()),
                          offset, len(rows), item.member_sha256))
            offset += len(rows)
    return parts


def restore_lowe_locations(events, offset):
    for event in events:
        if event.status in {'record', 'parse_failure'} and ':' in event.source_location:
            member, number = event.source_location.rsplit(':', 1)
            if number.isdecimal():
                location = f'{member}:{int(number) + offset}'
                source = event.record
                if source is not None:
                    source = replace(source, source_record_id=location, source_location=location)
                event = replace(event, source_location=location, record=source)
        yield event


def _read_result(directory: Path) -> dict:
    report = json.loads((directory / 'summary.json').read_bytes())
    if report['artifact_sha256'] != {name: sha256_file(directory / name) for name in _SCAN_ARTIFACTS}:
        raise ValueError(f'Normalization artifacts have changed: {directory}')
    return report


def normalize(job, snapshot_directory: Path, digest: str, output: Path, limit: int | None):
    item, offset, expected_rows, full_member_sha256 = job
    RDLogger.DisableLog('rdApp.*')
    source = item.manifest.source
    name = f'{item.member_name}:{offset}' if expected_rows is not None else item.member_name
    context = (digest, IMPLEMENTATION_DIGEST, item.manifest.fingerprint, name, item.member_sha256, limit)
    cache_id = sha256(repr(context).encode()).hexdigest()
    directory = output / cache_id
    if directory.exists():
        failure = adapters._preflight(item, lowe=source == 'uspto')
        if failure is None:
            return _read_result(directory)
        return {
            'input': name, 'adapter': {failure.status: 1}, 'normalized': {}, 'matches': {},
            'elapsed_seconds': 0, 'error_examples': [asdict(failure)],
        }
    snapshot = load_universe(snapshot_directory, digest)
    with TemporaryDirectory(dir=output, prefix='.scan-') as staging:
        report = _normalize_partition(job, snapshot, Path(staging), limit)
        report['input'] = name
        if report['complete'] or limit is not None and not (
            {'source_unavailable', 'source_refused', 'source_integrity_failed'} & report['adapter'].keys()
        ):
            report.update({
                'index': str(directory / 'product-index.sqlite'),
                'match_path': str(directory / 'matches.jsonl'),
                'unclassified_match_path': str(directory / 'unclassified-matches.jsonl'),
                'artifact_sha256': {name: sha256_file(Path(staging) / name) for name in _SCAN_ARTIFACTS},
            })
            finished = Path(staging)
            (finished / 'summary.json').write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
            try:
                finished.rename(directory)
            except OSError:
                if not (directory / 'summary.json').is_file():
                    raise
                return _read_result(directory)
        else:
            # Keep diagnostics without caching a failed or incomplete scan as a result.
            with open(output / 'failures.jsonl', 'a', encoding='utf-8') as failures:
                failures.write(json.dumps(report, sort_keys=True) + '\n')
        return report


def _normalize_partition(job, snapshot, directory: Path, limit: int | None) -> dict:
    item, offset, expected_rows, full_member_sha256 = job
    digest = snapshot.digest
    source = item.manifest.source
    events = (iter_lowe if source == 'uspto' else iter_ord)(item)
    if expected_rows is not None:
        events = restore_lowe_locations(events, offset)
    standardizer = ReactionStandardizer(digest)
    matcher = LigandMatcher(snapshot)
    counts = Counter()
    reactions = Counter()
    matches = Counter()
    unclassified_matches = Counter()
    errors = []
    started = monotonic()
    match_path = directory / 'matches.jsonl'
    leads_path = directory / 'unclassified-matches.jsonl'
    index_path = directory / 'product-index.sqlite'
    stream = iter_normalized(events if limit is None else islice(events, limit), standardizer, matcher)
    with ProductIndex(index_path, digest) as index, match_path.open('w') as match_file, leads_path.open('w') as leads_file:
        def normalized_records():
            for entry in stream:
                event = entry.adapter_event
                counts[event.status] += 1
                if event.reason and len(errors) < 10:
                    error = {'status': event.status, 'reason': event.reason,
                             'location': event.source_location}
                    if event.expected_sha256 is not None:
                        error.update(expected_sha256=event.expected_sha256,
                                     observed_sha256=event.observed_sha256)
                    errors.append(error)
                if entry.record is None:
                    continue
                reactions[entry.record.status] += 1
                if entry.record.source_record.record_type == 'unclassified':
                    counts['record_type_unresolved'] += 1
                    for match in entry.matches:
                        unclassified_matches[match.comparison] += 1
                        lead = {'match': asdict(match), 'source_record_id': entry.record.source_record.source_record_id,
                                'source_location': entry.record.source_record.source_location}
                        leads_file.write(json.dumps(lead, sort_keys=True) + '\n')
                    continue
                for match in entry.matches:
                    matches[match.comparison] += 1
                    match_file.write(json.dumps(asdict(match), sort_keys=True) + '\n')
                if entry.record.status in {'standardized', 'partial'}:
                    yield entry.record

        index.add(normalized_records())
    report = {'source': source, 'member': item.member_name,
              'manifest': asdict(item.manifest), 'universe_digest': digest, 'implementation_sha256': IMPLEMENTATION_DIGEST,
              'adapter': dict(counts), 'normalized': dict(reactions), 'matches': dict(matches),
              'unclassified_matches': dict(unclassified_matches),
              'complete': limit is None and counts['completed'] == 1 and
                          (expected_rows is None or counts['record'] + counts['parse_failure'] == expected_rows),
              'coverage_scope': 'partition' if expected_rows is not None else 'source_input',
              'line_offset': offset, 'partition_rows': expected_rows, 'sample_limit': limit,
              'member_sha256': full_member_sha256, 'partition_sha256': item.member_sha256 if expected_rows else None,
              'error_examples': errors,
              'elapsed_seconds': round(monotonic() - started, 2)}
    return report


def _input_size(item: AdapterInput) -> int:
    try:
        return item.path.stat().st_size
    except OSError:
        return -1


def scan_inventory(inventory_path: Path, source_directory: Path, snapshot_path: Path, output: Path, *,
                   workers: int = 8, sample: int | None = None) -> dict:
    """Scan all pinned inputs or an explicitly limited pilot, with a receipt per result."""
    if workers < 1 or (sample is not None and sample < 1):
        raise ValueError('Workers and sample size must be positive')
    snapshot = load_universe(snapshot_path.parent, snapshot_path.stem)
    output = output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    items = list(load_inputs(inventory_path, source_directory))
    if not items:
        raise ValueError('A source inventory must contain at least one pinned file')
    if sample is not None:
        sorted_items = sorted(items, key=_input_size, reverse=True)
        largest_by_source = {}
        for item in sorted_items:
            largest_by_source.setdefault(item.manifest.source, item)
        items = list(largest_by_source.values())
    jobs = []
    failed = []
    failure_details = []
    for item in items:
        if item.manifest.source == 'uspto' and sample is None:
            failure = adapters._preflight(item, lowe=True)
            if failure is not None:
                failed.append((item.member_name, 0, {failure.status: 1}))
                failure_details.append({'member': item.member_name, **asdict(failure)})
                continue
            try:
                jobs.extend(make_lowe_partitions(item, output / 'lowe-partitions', 100_000))
            except OSError as exc:
                failed.append((item.member_name, 0, {'source_unavailable': 1}))
                failure_details.append({'member': item.member_name, 'status': 'source_unavailable',
                                        'reason': str(exc)})
            except ValueError as exc:
                failed.append((item.member_name, 0, {'partition_unsupported': 1}))
                failure_details.append({'member': item.member_name, 'status': 'partition_unsupported',
                                        'reason': str(exc)})
        else:
            jobs.append((item, 0, None, item.member_sha256))
    jobs.sort(key=lambda job: _input_size(job[0]), reverse=True)
    print(f'{len(jobs)} physical scan inputs, {len(items)} pinned source files', flush=True)
    complete = []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        pending = {
            pool.submit(normalize, job, snapshot_path.parent, snapshot.digest, output, sample): job
            for job in jobs
        }
        for result in as_completed(pending):
            item, offset, _, _ = pending[result]
            try:
                report = result.result()
            except Exception as exc:
                print(item.member_name, type(exc).__name__, str(exc), flush=True)
                failed.append((item.member_name, offset, type(exc).__name__))
                failure_details.append({'member': item.member_name, 'line_offset': offset,
                                        'status': type(exc).__name__, 'reason': str(exc)})
                continue
            print(report['input'], report['adapter'], report['normalized'], report['matches'],
                  report['elapsed_seconds'], flush=True)
            if 'index' not in report:
                failed.append((item.member_name, offset, report['adapter']))
                failure_details.extend({'member': item.member_name, 'line_offset': offset, **example}
                                       for example in report['error_examples'])
            else:
                complete.append(report['input'])
    result = {
        'universe_digest': snapshot.digest, 'sample_limit': sample, 'source_files': len(items),
        'partitions': len(jobs), 'complete': sample is None and not failed and len(complete) == len(jobs),
        'processed': sorted(complete), 'failed': sorted(failed, key=lambda entry: (entry[0], entry[1])),
        'failure_details': sorted(failure_details, key=lambda row: (row['member'], row.get('line_offset', 0))),
    }
    with TemporaryDirectory(dir=output, prefix='.run-') as staging:
        receipt = Path(staging) / 'scan-run.json'
        receipt.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
        receipt.replace(output / receipt.name)
    return result
