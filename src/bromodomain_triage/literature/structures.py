"""One-time structure standardization and exact verification gates."""
from __future__ import annotations

import hashlib
import json
import re
from collections.abc import Callable, Mapping
from dataclasses import dataclass
from urllib.parse import quote

from bromodomain_triage.chemistry.errors import StandardisationError
from bromodomain_triage.chemistry.standardise import standardise_structure
from bromodomain_triage.orchestration.errors import ContractError

from .models import ExtractionCandidate, LiteratureDocument
from .models import _sha256, fingerprint
from .network import ClassifiedPayload, EgressPolicy, EgressRefused, ServiceUnavailable

INCHIKEY = re.compile(r"^[A-Z]{14}-[A-Z]{10}-[A-Z]$")


def text_sha256(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


@dataclass(frozen=True)
class StandardizedStructure:
    candidate_key: str
    raw_smiles_sha256: str
    parent_smiles: str | None
    inchikey: str | None
    before_standardization_sha256: str
    after_standardization_sha256: str | None
    status: str = "standardized"
    reason: str = ""

    @property
    def verified_identity(self) -> tuple[str, str]:
        if self.status != "standardized" or self.parent_smiles is None or self.inchikey is None:
            raise ContractError("candidate structure could not be standardized")
        return self.parent_smiles, self.inchikey


def standardize_candidate(candidate: ExtractionCandidate) -> StandardizedStructure:
    """The only direct raw-SMILES standardization call in the literature path."""
    raw = candidate.raw_smiles or ""
    before = text_sha256(raw)
    if not raw:
        return StandardizedStructure(candidate.content_key, before, None, None, before, None, "parse_failed", "raw_smiles_absent")
    try:
        result = standardise_structure(raw)
    except StandardisationError:
        return StandardizedStructure(candidate.content_key, before, None, None, before, None, "parse_failed", "standardization_parse_failed")
    return StandardizedStructure(
        candidate_key=candidate.content_key,
        raw_smiles_sha256=before,
        parent_smiles=result.parent_smiles,
        inchikey=result.inchikey,
        before_standardization_sha256=before,
        after_standardization_sha256=text_sha256(result.parent_smiles),
    )


@dataclass(frozen=True)
class StructureVerification(LiteratureDocument):
    candidate_key: str
    method: str
    status: str
    before_standardization_sha256: str
    standardized_parent_smiles: str | None = None
    standardized_parent_inchikey: str | None = None
    after_standardization_sha256: str | None = None
    depiction_sha256: str | None = None
    database_identifier: str | None = None
    endpoint: str | None = None
    retrieved_at: str | None = None
    request_sha256: str | None = None
    response_sha256: str | None = None
    primary_reading_fingerprint: str | None = None
    secondary_reading_fingerprint: str | None = None
    primary_reading: dict[str, str] | None = None
    secondary_reading: dict[str, str] | None = None
    reason: str = ""
    verification_fingerprint: str = ""

    def __post_init__(self) -> None:
        super().__post_init__()
        if self.method not in {"pubchem_exact_inchikey", "chembl_exact_inchikey", "independent_ocsr"}:
            raise ContractError("unknown structure verification method")
        if self.status not in {"verified", "unverified", "ocsr_disagreement", "unavailable", "refused"}:
            raise ContractError("unknown structure verification status")
        if not re.fullmatch(r"[0-9a-f]{64}", self.candidate_key):
            raise ContractError("structure verification needs candidate content key")
        _sha256(self.before_standardization_sha256, "before standardization digest")
        if self.status == "verified":
            if not self.standardized_parent_smiles or not self.standardized_parent_inchikey or INCHIKEY.fullmatch(self.standardized_parent_inchikey) is None:
                raise ContractError("verified structure needs standardized parent SMILES/InChIKey")
            _sha256(self.after_standardization_sha256, "after standardization digest")
            if self.method != "independent_ocsr" and not all((self.database_identifier, self.endpoint, self.retrieved_at, self.request_sha256, self.response_sha256)):
                raise ContractError("database verification needs database ID and request/response provenance")
            if self.request_sha256 is not None:
                _sha256(self.request_sha256, "structure verification request digest")
            if self.response_sha256 is not None:
                _sha256(self.response_sha256, "structure verification response digest")
            if self.method == "independent_ocsr" and not all((self.depiction_sha256, self.primary_reading_fingerprint, self.secondary_reading_fingerprint)):
                raise ContractError("OCSR agreement needs same-depiction independent reading fingerprints")
        elif self.status == "ocsr_disagreement" and not self.reason:
            raise ContractError("OCSR disagreement needs a reason")
        expected = fingerprint({**self.to_dict(), "verification_fingerprint": ""})
        if self.verification_fingerprint and self.verification_fingerprint != expected:
            raise ContractError("structure-verification fingerprint drift")
        object.__setattr__(self, "verification_fingerprint", expected)

    @property
    def publication_eligible(self) -> bool:
        return self.status == "verified"

    def binds(self, candidate: ExtractionCandidate, standardized: StandardizedStructure) -> bool:
        return (
            self.candidate_key == candidate.content_key
            and self.before_standardization_sha256 == standardized.before_standardization_sha256
            and self.standardized_parent_smiles == standardized.parent_smiles
            and self.standardized_parent_inchikey == standardized.inchikey
            and self.after_standardization_sha256 == standardized.after_standardization_sha256
            and (candidate.depiction_sha256 is None or self.depiction_sha256 in {None, candidate.depiction_sha256})
        )


def negative_verification(standardized: StandardizedStructure, *, method: str = "pubchem_exact_inchikey", reason: str = "standardization_failed") -> StructureVerification:
    return StructureVerification(
        candidate_key=standardized.candidate_key,
        method=method,
        status="unverified",
        before_standardization_sha256=standardized.before_standardization_sha256,
        standardized_parent_smiles=standardized.parent_smiles,
        standardized_parent_inchikey=standardized.inchikey,
        after_standardization_sha256=standardized.after_standardization_sha256,
        reason="standardization_failed" if standardized.status != "standardized" else reason,
    )


class ChemicalDatabaseVerifier:
    """Exact standardized-parent identity against cached/live PubChem or ChEMBL."""

    def __init__(self, policy: EgressPolicy | None = None) -> None:
        self.policy = policy or EgressPolicy()

    def verify_cached(
        self,
        candidate: ExtractionCandidate,
        standardized: StandardizedStructure,
        response: bytes | Mapping[str, object],
        *,
        database: str,
        match_type: str,
        endpoint: str,
        retrieved_at: str,
        request_sha256: str,
        response_sha256: str | None = None,
    ) -> StructureVerification:
        parent_smiles, inchikey = standardized.verified_identity
        raw = response if isinstance(response, bytes) else json.dumps(response, sort_keys=True).encode()
        common = dict(
            candidate_key=candidate.content_key,
            method=f"{database}_exact_inchikey" if database in {"pubchem", "chembl"} else "pubchem_exact_inchikey",
            before_standardization_sha256=standardized.before_standardization_sha256,
            standardized_parent_smiles=parent_smiles,
            standardized_parent_inchikey=inchikey,
            after_standardization_sha256=standardized.after_standardization_sha256,
            database_identifier=None,
            endpoint=endpoint,
            retrieved_at=retrieved_at,
            request_sha256=request_sha256,
            response_sha256=response_sha256 or hashlib.sha256(raw).hexdigest(),
        )
        if database not in {"pubchem", "chembl"} or match_type != "exact_inchikey":
            return StructureVerification(**common, status="unverified", reason="non_exact_or_unknown_match_type")
        try:
            document = json.loads(raw)
            if database == "pubchem":
                records = document["PropertyTable"]["Properties"]
            else:
                records = document["molecules"]
            if not isinstance(records, list) or not records:
                raise LookupError("empty")
            if len(records) != 1 or not isinstance(records[0], Mapping):
                return StructureVerification(**common, status="unverified", reason="ambiguous_database_response")
            record = records[0]
            if database == "pubchem":
                identifier = str(record["CID"])
                database_key = str(record["InChIKey"])
                database_smiles = str(record.get("SMILES") or record.get("IsomericSMILES") or record.get("ConnectivitySMILES") or "")
            else:
                identifier = str(record["molecule_chembl_id"])
                structures = record["molecule_structures"]
                database_key = str(structures["standard_inchi_key"])
                database_smiles = str(structures["canonical_smiles"])
            if not database_smiles:
                raise ValueError("database structure absent")
        except LookupError:
            return StructureVerification(**common, status="unverified", reason="empty_database_response")
        except (UnicodeDecodeError, json.JSONDecodeError, KeyError, TypeError, ValueError):
            return StructureVerification(**common, status="unverified", reason="database_response_parse_failed")
        try:
            database_standard = standardise_structure(database_smiles)
        except StandardisationError:
            return StructureVerification(**common, status="unverified", reason="database_structure_parse_failed")
        if database_key != inchikey or database_standard.inchikey != inchikey or database_standard.parent_smiles != parent_smiles:
            return StructureVerification(**common, status="unverified", reason="standardized_parent_inchikey_mismatch")
        return StructureVerification(
            **{**common, "database_identifier": f"{'CID' if database == 'pubchem' else 'ChEMBL'}:{identifier}"},
            status="verified",
            reason="exact_standardized_parent_identity_match",
        )

    def verify_live(
        self,
        candidate: ExtractionCandidate,
        standardized: StandardizedStructure,
        *,
        database: str,
        match_type: str,
        retrieved_at: str,
        source_classification: str = "public",
        sender: Callable[[str, float, int], tuple[int, Mapping[str, str], bytes]] | None = None,
    ) -> StructureVerification:
        parent_smiles, inchikey = standardized.verified_identity
        if database == "pubchem":
            endpoint = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/inchikey/" + quote(inchikey, safe="") + "/property/IsomericSMILES,InChIKey/JSON"
        elif database == "chembl":
            endpoint = "https://www.ebi.ac.uk/chembl/api/data/molecule?molecule_structures__standard_inchi_key=" + quote(inchikey, safe="") + "&format=json"
        else:
            raise ValueError("database must be pubchem or chembl")
        request_hash = fingerprint({"database": database, "match_type": match_type, "inchikey": inchikey})
        try:
            # Raw structure AND derived InChIKey/connectivity inherit the same classification.
            raw, _ = self.policy.send_bytes(
                endpoint,
                [ClassifiedPayload({"raw_smiles": candidate.raw_smiles, "derived_inchikey": inchikey}, source_classification)],
                sender,
            )
        except (EgressRefused, ServiceUnavailable) as exc:
            return StructureVerification(
                candidate_key=candidate.content_key,
                method=f"{database}_exact_inchikey",
                status="refused" if isinstance(exc, EgressRefused) else "unavailable",
                before_standardization_sha256=standardized.before_standardization_sha256,
                standardized_parent_smiles=parent_smiles,
                standardized_parent_inchikey=inchikey,
                after_standardization_sha256=standardized.after_standardization_sha256,
                endpoint=None if isinstance(exc, EgressRefused) else endpoint,
                retrieved_at=retrieved_at,
                request_sha256=request_hash,
                reason="egress_refused" if isinstance(exc, EgressRefused) else "chemical_database_unavailable",
            )
        return self.verify_cached(
            candidate, standardized, raw, database=database, match_type=match_type,
            endpoint=endpoint, retrieved_at=retrieved_at, request_sha256=request_hash,
            response_sha256=hashlib.sha256(raw).hexdigest(),
        )


def verify_independent_ocsr(
    candidate: ExtractionCandidate,
    standardized: StandardizedStructure,
    primary: "OCSRReading",
    secondary: "OCSRReading",
    *,
    database_verification: StructureVerification | None = None,
) -> StructureVerification:
    """Same-depiction independent agreement; disagreement dominates every other gate."""
    from .acquisition import OCSRReading

    parent_smiles, inchikey = standardized.verified_identity
    common = dict(
        candidate_key=candidate.content_key,
        method="independent_ocsr",
        before_standardization_sha256=standardized.before_standardization_sha256,
        standardized_parent_smiles=parent_smiles,
        standardized_parent_inchikey=inchikey,
        after_standardization_sha256=standardized.after_standardization_sha256,
        depiction_sha256=candidate.depiction_sha256,
        primary_reading_fingerprint=primary.fingerprint,
        secondary_reading_fingerprint=secondary.fingerprint,
        primary_reading=primary.to_dict(),
        secondary_reading=secondary.to_dict(),
    )
    same_depiction = (
        candidate.depiction_sha256 is not None
        and primary.depiction_sha256 == candidate.depiction_sha256
        and secondary.depiction_sha256 == candidate.depiction_sha256
        and primary.depiction_region == candidate.location.depiction_region
        and secondary.depiction_region == candidate.location.depiction_region
        and primary.source_content_sha256 == candidate.source_content_sha256
        and secondary.source_content_sha256 == candidate.source_content_sha256
    )
    independent = (
        primary.distribution != secondary.distribution
        and primary.source_revision != secondary.source_revision
        and primary.manifest_sha256 != secondary.manifest_sha256
    )
    if not same_depiction or not independent:
        return StructureVerification(**common, status="unverified", reason="ocsr_depiction_or_engine_independence_failed")
    try:
        primary_standard = standardise_structure(primary.raw_smiles)
        secondary_standard = standardise_structure(secondary.raw_smiles)
    except StandardisationError:
        return StructureVerification(**common, status="unverified", reason="ocsr_structure_parse_failed")
    if (
        primary_standard.inchikey != secondary_standard.inchikey
        or primary_standard.parent_smiles != secondary_standard.parent_smiles
        or primary_standard.inchikey != inchikey
        or primary_standard.parent_smiles != parent_smiles
    ):
        # Deliberately evaluated without consulting database_verification: an
        # exact database match for either single output cannot waive disagreement.
        return StructureVerification(**common, status="ocsr_disagreement", reason="ocsr_disagreement")
    if database_verification is not None and database_verification.status == "ocsr_disagreement":
        return StructureVerification(**common, status="ocsr_disagreement", reason="ocsr_disagreement")
    return StructureVerification(**common, status="verified", reason="independent_same_depiction_canonical_agreement")


__all__ = [
    "ChemicalDatabaseVerifier", "StandardizedStructure", "StructureVerification",
    "negative_verification", "standardize_candidate", "text_sha256", "verify_independent_ocsr",
]
