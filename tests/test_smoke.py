"""Smoke test: project scaffolding imports and RDKit substrate is available."""

import bromodomain_triage


def test_package_imports():
    assert bromodomain_triage.__version__ == "0.1.0"


def test_rdkit_available():
    import rdkit

    assert rdkit.__version__ >= "2024.03"
