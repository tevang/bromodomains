"""Tamper-evident durable journals for coordinator-only literature writes."""
from __future__ import annotations

import json
from pathlib import Path

from bromodomain_triage.orchestration.errors import PublicationError
from bromodomain_triage.orchestration.persistence import atomic_write_json

from .models import fingerprint

PUBLICATION_STATES = ("prepared", "ledger_committed", "writer_completed", "verified", "phase_committed")


class LiteraturePublicationJournal:
    """One exact expected-row batch; journal updates never roll back evidence."""

    def __init__(self, path: str | Path, *, batch_key: str) -> None:
        self.path = Path(path)
        self.batch_key = batch_key
        if self.path.exists():
            try:
                document = json.loads(self.path.read_text(encoding="utf-8"))
            except (OSError, json.JSONDecodeError) as exc:
                raise PublicationError("literature publication journal is malformed") from exc
            if not isinstance(document, dict):
                raise PublicationError("literature publication journal must be an object")
            self._document = document
            self._validate()
        else:
            self.path.parent.mkdir(parents=True, exist_ok=True)
            self._document = {
                "schema_version": 1,
                "journal_kind": "literature-publication.v1",
                "batch_key": batch_key,
                "state": "prepared",
                "history": ["prepared"],
                "writer_completed": False,
                "curation_writer_completed": False,
            }
            self._save()

    def _validate(self) -> None:
        document = self._document
        if (
            document.get("schema_version") != 1
            or document.get("journal_kind") != "literature-publication.v1"
            or document.get("batch_key") != self.batch_key
            or document.get("state") not in PUBLICATION_STATES
            or not isinstance(document.get("history"), list)
            or not document["history"]
            or document["history"][-1] != document["state"]
            or document["history"] != list(PUBLICATION_STATES[:len(document["history"])])
        ):
            raise PublicationError("literature publication journal identity/history drift")
        digest = document.get("journal_fingerprint")
        expected = fingerprint({key: value for key, value in document.items() if key != "journal_fingerprint"})
        if digest != expected:
            raise PublicationError("literature publication journal digest tampering")

    def _save(self) -> None:
        self._document["journal_fingerprint"] = fingerprint({
            key: value for key, value in self._document.items() if key != "journal_fingerprint"
        })
        atomic_write_json(self.path, self._document, safe=True)

    @property
    def state(self) -> str:
        return str(self._document["state"])

    @property
    def committed(self) -> bool:
        return self.state == "phase_committed"

    @property
    def document(self) -> dict[str, object]:
        return json.loads(json.dumps(self._document))

    def prepare(self, **details: object) -> None:
        if self.state != "prepared":
            self._require_identity(details)
            return
        self._require_identity(details)
        self._document.update(details)
        self._save()

    def _require_identity(self, details: dict[str, object]) -> None:
        for name, value in details.items():
            if name in self._document and self._document[name] != value:
                raise PublicationError(f"literature publication journal identity {name!r} was rebound")

    def mark_curation_writer_complete(self, identities: dict[str, str]) -> None:
        self._require_identity({"expected_compound_identities": identities})
        if self.state != "prepared":
            if self._document.get("curation_writer_completed") is True and self._document.get("actual_compound_identities") == identities:
                return
            raise PublicationError("curation completion cannot be recorded in this journal state")
        if self._document.get("curation_writer_completed") not in {False, True}:
            raise PublicationError("curation completion marker is malformed")
        self._document["curation_writer_completed"] = True
        self._document["actual_compound_identities"] = identities
        self._save()

    def advance(self, state: str, **details: object) -> None:
        if state not in PUBLICATION_STATES:
            raise PublicationError("unknown literature publication journal state")
        expected = PUBLICATION_STATES[PUBLICATION_STATES.index(self.state) + 1] if not self.committed else None
        if state != expected:
            raise PublicationError(f"invalid literature journal transition {self.state!r} -> {state!r}")
        self._require_identity(details)
        self._document.update(details)
        if state == "writer_completed":
            self._document["writer_completed"] = True
        self._document["state"] = state
        self._document["history"].append(state)
        self._save()

    def fail(self, error: BaseException) -> None:
        self._document["last_error_type"] = type(error).__name__
        self._save()


__all__ = ["LiteraturePublicationJournal", "PUBLICATION_STATES"]
