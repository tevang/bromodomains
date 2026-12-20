"""Run the production normalizer over the verified local Lowe and ORD inputs."""

from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict, replace
from datetime import datetime, timezone
from hashlib import sha256
from itertools import islice
import json
from pathlib import Path
from time import monotonic

from rdkit import RDLogger

from bromodomain_triage.reactions import adapters, matching, product_index, _participants
from bromodomain_triage.reactions.adapters import AdapterInput, iter_lowe, iter_ord
from bromodomain_triage.reactions.matching import LigandMatcher, ReactionStandardizer, iter_normalized
from bromodomain_triage.reactions.models import SourceManifest
from bromodomain_triage.reactions.product_index import ProductIndex
from bromodomain_triage.reactions.sources import LICENCE_REGISTRY
from bromodomain_triage.reactions.universe import load_universe


ROOT = Path(__file__).parent
IMPLEMENTATION_DIGEST = sha256(b''.join(
    Path(module.__file__).read_bytes() for module in (adapters, matching, _participants, product_index)
) + Path(__file__).read_bytes()).hexdigest()


def load_inputs():
    inventory = json.loads((ROOT / 'verified-source-inventory.json').read_bytes())
    for spec in inventory:
        source = spec['source']
        member = spec['member']
        if source == 'uspto':
            archive_name = 'lowe-applications.7z' if 'applications' in member else 'lowe-grants.7z'
            archive = ROOT / archive_name
            data = ROOT / member
            digest = spec['archive_sha256']
        else:
            archive = None
            data = ROOT / 'ord-data' / member
            digest = spec['sha256']
        retrieved = datetime.fromtimestamp((archive or data).stat().st_mtime, timezone.utc).isoformat()
        manifest = SourceManifest(source, spec['distribution'], spec['revision'], retrieved,
                                  spec['url'], digest, LICENCE_REGISTRY[source], source, True, True)
        yield AdapterInput(manifest, data, archive, member, spec.get('member_sha256'),
                           'Member extracted from the verified Figshare archive' if archive else None)


def make_lowe_partitions(item, size):
    if adapters._hash(item.path) != item.member_sha256:
        raise ValueError(f'Original tabular input has changed: {item.member_name}')
    if adapters._hash(item.archive_path) != item.manifest.sha256:
        raise ValueError(f'Original archive has changed: {item.member_name}')
    directory = ROOT / 'lowe-partitions' / item.member_sha256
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
            part.write_bytes(data)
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


def normalize(job, digest, output, limit):
    item, offset, expected_rows, full_member_sha256 = job
    RDLogger.DisableLog('rdApp.*')
    source = item.manifest.source
    name = f'{item.member_name}:{offset}' if expected_rows is not None else item.member_name
    context = (digest, IMPLEMENTATION_DIGEST, item.manifest.fingerprint, name, item.member_sha256, limit)
    cache_id = sha256(repr(context).encode()).hexdigest()
    directory = output / cache_id
    directory.mkdir(exist_ok=True)
    summary_path = directory / 'summary.json'
    if summary_path.exists():
        return json.loads(summary_path.read_bytes())
    snapshot = load_universe(ROOT / 'production-universe/snapshots', digest)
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
                    errors.append({'status': event.status, 'reason': event.reason,
                                   'location': event.source_location})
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
    report = {'source': source, 'input': name, 'member': item.member_name,
              'manifest': asdict(item.manifest), 'universe_digest': digest, 'implementation_sha256': IMPLEMENTATION_DIGEST,
              'adapter': dict(counts), 'normalized': dict(reactions), 'matches': dict(matches),
              'unclassified_matches': dict(unclassified_matches),
              'complete': limit is None and counts['completed'] == 1 and
                          (expected_rows is None or counts['record'] + counts['parse_failure'] == expected_rows),
              'coverage_scope': 'partition' if expected_rows is not None else 'source_input',
              'line_offset': offset, 'partition_rows': expected_rows, 'sample_limit': limit,
              'member_sha256': full_member_sha256, 'partition_sha256': item.member_sha256 if expected_rows else None,
              'error_examples': errors, 'index': str(index_path), 'match_path': str(match_path),
              'elapsed_seconds': round(monotonic() - started, 2)}
    temp = summary_path.with_suffix('.tmp')
    temp.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    temp.replace(summary_path)
    return report


def main():
    parser = ArgumentParser()
    parser.add_argument('--sample', type=int)
    parser.add_argument('--workers', type=int, default=8)
    args = parser.parse_args()
    digest = json.loads((ROOT / 'production-universe/result.json').read_bytes())['digest']
    output = ROOT / ('normalized-sample' if args.sample else 'normalized-corpora')
    output.mkdir(exist_ok=True)
    items = list(load_inputs())
    if args.sample:
        sorted_items = sorted(items, key=lambda item: item.path.stat().st_size, reverse=True)
        items = [next(item for item in sorted_items if item.manifest.source == source) for source in ('uspto', 'ord')]
    jobs = []
    for item in items:
        if item.manifest.source == 'uspto' and not args.sample:
            jobs.extend(make_lowe_partitions(item, 100000))
        else:
            jobs.append((item, 0, None, item.member_sha256))
    jobs.sort(key=lambda job: job[0].path.stat().st_size, reverse=True)
    print(f'{len(jobs)} physical scan inputs, {len(items)} pinned source files', flush=True)
    failed = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        pending = {pool.submit(normalize, job, digest, output, args.sample): job[0] for job in jobs}
        for result in as_completed(pending):
            item = pending[result]
            try:
                report = result.result()
            except Exception as exc:
                print(item.member_name, type(exc).__name__, str(exc), flush=True)
                failed.append(item.member_name)
                continue
            print(report['input'], report['adapter'], report['normalized'], report['matches'],
                  report['elapsed_seconds'], flush=True)
            if not args.sample and not report['complete']:
                failed.append(item.member_name)
    if failed:
        raise SystemExit(f'{len(failed)} inputs require recovery')


if __name__ == '__main__':
    main()
