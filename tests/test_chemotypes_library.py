"""Offline tests for the curated KAc-mimetic motif library (tasks 1.2/1.3/2.2).

Covers normative anchor c (11-class minimum coverage + RDKit-parseable SMARTS)
and normative anchor d (fixture-vocabulary ids resolve to library ids).
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from rdkit import Chem

from bromodomain_triage.chemotypes.library import (
    FIXTURE_VOCABULARY_IDS,
    LIBRARY_PATH,
    MOTIF_LIBRARY_VERSION,
    REQUIRED_CLASSES,
    LibraryValidationError,
    load_library,
)

def test_committed_library_loads_and_is_valid():
    library = load_library(LIBRARY_PATH)
    assert library.version == MOTIF_LIBRARY_VERSION


def test_required_class_coverage():
    library = load_library(LIBRARY_PATH)
    missing = REQUIRED_CLASSES - library.covered_classes
    assert not missing, f"spec-required motif classes missing: {sorted(missing)}"


def test_all_smarts_rdkit_parseable():
    library = load_library(LIBRARY_PATH)
    for motif in library.motifs:
        assert Chem.MolFromSmarts(motif.smarts) is not None, motif.id


def test_fixture_vocabulary_ids_resolve():
    library = load_library(LIBRARY_PATH)
    ids = set(library.by_id)
    assert FIXTURE_VOCABULARY_IDS <= ids
    # The fixture's named motifs must be distinct library entries with the
    # expected class mapping (acetamido-aryl is an aryl member of acetamide).
    assert library.by_id["acetamido-aryl"].motif_class == "acetamide"
    assert library.by_id["1-methyl-pyrazole"].motif_class == "1-methyl-pyrazole"


def test_every_motif_carries_justification_and_citation():
    library = load_library(LIBRARY_PATH)
    for motif in library.motifs:
        assert motif.justification, motif.id
        assert motif.citation_dois, motif.id


def test_version_mismatch_fails_validation(tmp_path: Path):
    raw = json.loads(LIBRARY_PATH.read_text())
    raw["library_version"] = "999"
    bad = tmp_path / "bad.json"
    bad.write_text(json.dumps(raw))
    with pytest.raises(LibraryValidationError, match="library_version"):
        load_library(bad)


def test_missing_required_class_fails_validation(tmp_path: Path):
    raw = json.loads(LIBRARY_PATH.read_text())
    raw["motifs"] = [m for m in raw["motifs"] if m["class"] != "thiazole-amide"]
    bad = tmp_path / "bad.json"
    bad.write_text(json.dumps(raw))
    with pytest.raises(LibraryValidationError, match="classes not covered"):
        load_library(bad)
