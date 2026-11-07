"""Shared canonical serialisation and errors for promiscuity artefacts."""

from __future__ import annotations

import hashlib
import json
from collections.abc import Mapping
from typing import Any


class PromiscuityValidationError(ValueError):
    """A derived public observation or availability artefact is invalid."""


def canonical_json(value: Any) -> str:
    """Return the one canonical JSON representation used by every hash."""

    return json.dumps(
        value,
        sort_keys=True,
        separators=(",", ":"),
        ensure_ascii=False,
        allow_nan=False,
    )


def fingerprint(value: Any) -> str:
    """SHA-256 over :func:`canonical_json` (UTF-8)."""

    return hashlib.sha256(canonical_json(value).encode("utf-8")).hexdigest()


def without_fields(record: Mapping[str, object], *fields: str) -> dict:
    return {key: value for key, value in record.items() if key not in fields}
