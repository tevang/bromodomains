"""Tiny synthetic engine subprocess fixtures; never real scientific evidence."""
from __future__ import annotations

import hashlib
from pathlib import Path

from bromodomain_triage.literature.engines import (
    BIOMINER_INVOCATION,
    BIOMINER_OUTPUT,
    ENGINE_HANDSHAKE_SCHEMA,
    EngineManifest,
)


def manifest_for(root: Path, **changes: object) -> EngineManifest:
    fields = dict(
        distribution="BioMiner",
        engine_kind="biominer",
        engine_version="1.0.0",
        source_revision="a" * 40,
        repository_url="https://github.com/jiaxianyan/BioMiner",
        code_license="MIT",
        install_root=str(root),
        entry_point="bin/fixture_engine",
        invocation_schema=BIOMINER_INVOCATION,
        output_schema=BIOMINER_OUTPUT,
        configuration_sha256=hashlib.sha256(b"synthetic engine config").hexdigest(),
    )
    fields.update(changes)
    return EngineManifest(**fields)


def receipt_for(manifest: EngineManifest, **changes: object) -> dict[str, str]:
    receipt = {
        "schema": ENGINE_HANDSHAKE_SCHEMA,
        "distribution": manifest.distribution,
        "version": manifest.engine_version,
        "source_revision": manifest.source_revision,
        "code_license": manifest.code_license,
        "invocation_schema": manifest.invocation_schema,
        "output_schema": manifest.output_schema,
    }
    receipt.update(changes)
    return receipt


def write_handshake_double(manifest: EngineManifest, **changes: str) -> Path:
    """Emulate a handshake only; this is not extraction or scientific evidence."""
    import json

    executable = manifest.executable
    executable.parent.mkdir(parents=True, exist_ok=True)
    receipt = receipt_for(manifest, **changes)
    executable.write_text(
        "#!/usr/bin/env python3\n"
        "import json, sys\n"
        "assert sys.argv[1:] == ['--literature-engine-handshake']\n"
        f"sys.stdout.write(json.dumps({receipt!r}))\n",
        encoding="utf-8",
    )
    executable.chmod(0o700)
    return executable


TSV_FIELDS = [
    "protein", "ligand", "assay_method", "assay_observable", "relation", "value", "units",
    "outcome", "threshold_value", "threshold_comparator", "raw_smiles", "depiction_sha256",
    "section", "paragraph", "table", "page", "figure", "region", "excerpt",
]


def write_biominer_fixture_executable(manifest: EngineManifest, rows: list[dict[str, str]] | None = None) -> Path:
    """Static output fixture for adapter tests, not a replacement extraction engine."""
    executable = manifest.executable
    executable.parent.mkdir(parents=True, exist_ok=True)
    receipt = receipt_for(manifest)
    default = {
        "protein": "BRD4", "ligand": "synthetic ligand", "assay_method": "TR-FRET",
        "assay_observable": "IC50", "relation": "=", "value": "1.2", "units": "uM",
        "outcome": "inconclusive", "threshold_value": "", "threshold_comparator": "",
        "raw_smiles": "CCO", "depiction_sha256": "", "section": "Results", "paragraph": "2",
        "table": "", "page": "1", "figure": "", "region": "", "excerpt": "",
    }
    cooked_rows = [{**default, **row} for row in (rows if rows is not None else [{}])]
    executable.write_text(
        "#!/usr/bin/env python3\n"
        "import csv, json, sys\n"
        "if sys.argv[1:] == ['--literature-engine-handshake']:\n"
        f"    sys.stdout.write(json.dumps({receipt!r}))\n"
        "    raise SystemExit(0)\n"
        "assert sys.argv[1] == '--pdf' and sys.argv[3] == '--output'\n"
        "with open(sys.argv[4], 'w', newline='', encoding='utf-8') as handle:\n"
        f"    writer = csv.DictWriter(handle, fieldnames={TSV_FIELDS!r}, delimiter='\\t', lineterminator='\\n')\n"
        "    writer.writeheader()\n"
        f"    writer.writerows({cooked_rows!r})\n",
        encoding="utf-8",
    )
    executable.chmod(0o700)
    return executable


def pdf_source_from(source_parts: dict, content: bytes):
    from bromodomain_triage.literature.models import SourceDocument

    return SourceDocument.from_dict({
        **source_parts,
        "content_sha256": hashlib.sha256(content).hexdigest(),
        "byte_count": len(content),
        "media_type": "application/pdf",
        "content_form": "pdf",
        "retrieval": {
            **source_parts["retrieval"],
            "media_type": "application/pdf",
            "response_sha256": hashlib.sha256(content).hexdigest(),
        },
        "snapshot_fingerprint": "",
    })
