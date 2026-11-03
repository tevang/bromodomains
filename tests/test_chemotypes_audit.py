"""Offline tests for the store-backed motif-library audit (tasks 2.1/2.2).

Normative anchor a: every justification entry must resolve to a retained
committed-store record whose standardised ligand matches the motif SMARTS and
which carries ``contacts_kac_asn=true``; any contradiction fails hard.
"""

from __future__ import annotations

from dataclasses import replace

import pytest

from bromodomain_triage.chemotypes.audit import AuditError, audit_library
from bromodomain_triage.chemotypes.library import (
    FIXTURE_VOCABULARY_IDS,
    LIBRARY_PATH,
    Library,
    load_library,
)


def test_audit_green_on_committed_v1_library():
    library = load_library(LIBRARY_PATH)
    audit_library(library)  # raises on any violation


def _tampered_library(base: Library, motif_id: str, **just_fields) -> Library:
    motifs = []
    for m in base.motifs:
        if m.id != motif_id:
            motifs.append(m)
            continue
        justs = [replace(j, **just_fields) for j in m.justification]
        motifs.append(replace(m, justification=tuple(justs)))
    return Library(version=base.version, created=base.created, motifs=tuple(motifs))


def test_audit_fails_on_wrong_pdb_id():
    library = load_library(LIBRARY_PATH)
    tampered = _tampered_library(library, "acetamide", pdb_id="9ZZZ")
    with pytest.raises(AuditError, match="no structure-store record"):
        audit_library(tampered)
    # the failure names the motif and the tampered entry
    with pytest.raises(AuditError, match=r"acetamide.*9ZZZ"):
        audit_library(tampered)


def test_audit_fails_on_non_matching_smarts():
    library = load_library(LIBRARY_PATH)
    # A SMARTS that can never match the recorded justification ligand
    # (a perchlorate anion): retained + kac=true still hold, the match must fail.
    tampered_motifs = [
        replace(m, smarts="[Cl][O][O][O][O]") if m.id == "thiadiazole-amide" else m
        for m in library.motifs
    ]
    tampered = Library(version=library.version, created=library.created, motifs=tuple(tampered_motifs))
    with pytest.raises(AuditError, match="matches no retained kac-contact ligand"):
        audit_library(tampered)


def test_audit_fixture_vocabulary_justifications_verified():
    # Normative anchor d end-to-end: fixture-named ids exist AND pass the
    # store-backed audit individually.
    library = load_library(LIBRARY_PATH)
    assert FIXTURE_VOCABULARY_IDS <= set(library.by_id)
    for motif in library.motifs:
        if motif.id in FIXTURE_VOCABULARY_IDS:
            audit_library(
                Library(version=library.version, created=library.created, motifs=(motif,))
            )
