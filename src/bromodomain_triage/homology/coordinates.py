"""Default-deny public-coordinate transport and model provenance.

No function in this module performs transport before checking the explicit
``allow_external_egress=True`` argument and an exact public endpoint. Cached
reads are offline. Confidential sequences/structures have no accepted input
surface here.
"""

from __future__ import annotations

import hashlib
import json
import math
import re
import statistics
import urllib.parse
import urllib.request
from collections.abc import Callable, Iterable, Mapping
from pathlib import Path

import gemmi
from bromodomain_triage.targets.model import DomainTarget
from bromodomain_triage.targets.seed import TargetSeed, load_seed
from bromodomain_triage.structures.mmcif import parse_mmcif

from .errors import CoordinateValidationError, ExternalEgressDenied
from .models import CoordinateModel, CoordinateResidue
from .pocket import AA3_TO_1, label_to_uniprot

Transport = Callable[[str], bytes]
DEFAULT_WORK_DIR = Path(".work/homology")
RCSB_DOWNLOAD_ROOT = "https://files.rcsb.org/download"
ALPHAFOLD_DOWNLOAD_ROOT = "https://alphafold.ebi.ac.uk/files"
_PDB_RE = re.compile(r"^[0-9][A-Za-z0-9]{3}$")


def _default_transport(url: str) -> bytes:
    request = urllib.request.Request(
        url,
        headers={"User-Agent": "bromodomain-triage-homology/1.0"},
    )
    with urllib.request.urlopen(request, timeout=60) as response:
        body = response.read()
        if response.status != 200 or not body:
            raise CoordinateValidationError(f"public retrieval failed: {url} HTTP {response.status}")
        return body


def _authorise(url: str, allow_external_egress: bool) -> None:
    if allow_external_egress is not True:
        raise ExternalEgressDenied(
            "external coordinate retrieval denied before transport; "
            "pass allow_external_egress=True explicitly"
        )
    parsed = urllib.parse.urlsplit(url)
    if parsed.scheme != "https" or parsed.query or parsed.fragment:
        raise ExternalEgressDenied(f"non-public or malformed coordinate URL refused: {url}")
    valid_rcsb = parsed.netloc == "files.rcsb.org" and (
        re.fullmatch(r"/download/[0-9][A-Za-z0-9]{3}\.cif", parsed.path) is not None
    )
    valid_af = parsed.netloc == "alphafold.ebi.ac.uk" and (
        re.fullmatch(r"/files/AF-[A-Za-z0-9]+-F1-model_v[0-9]+\.cif", parsed.path) is not None
    )
    if not (valid_rcsb or valid_af):
        raise ExternalEgressDenied(f"endpoint is outside the public RCSB/AlphaFold allowlist: {url}")


def _read_verified_cache(cache_path: Path) -> bytes:
    """Accept cache bytes only with their exact lowercase SHA-256 sidecar."""
    sidecar_path = cache_path.with_suffix(cache_path.suffix + ".sha256")
    try:
        body = cache_path.read_bytes()
    except OSError as exc:
        raise CoordinateValidationError(f"coordinate cache is unreadable: {cache_path}") from exc
    try:
        sidecar = sidecar_path.read_text(encoding="ascii")
    except FileNotFoundError as exc:
        raise CoordinateValidationError(
            f"coordinate cache checksum sidecar is missing: {sidecar_path}"
        ) from exc
    except (OSError, UnicodeDecodeError) as exc:
        raise CoordinateValidationError(
            f"coordinate cache checksum sidecar is unreadable: {sidecar_path}"
        ) from exc
    if re.fullmatch(r"[0-9a-f]{64}\n?", sidecar) is None:
        raise CoordinateValidationError(
            f"coordinate cache checksum sidecar is malformed: {sidecar_path}"
        )
    actual = hashlib.sha256(body).hexdigest()
    if sidecar.strip() != actual:
        raise CoordinateValidationError(
            f"coordinate cache content hash mismatch: {cache_path}; "
            f"sidecar={sidecar.strip()}, actual={actual}"
        )
    return body


def _fetch_cached(
    url: str,
    cache_path: Path,
    *,
    allow_external_egress: bool,
    transport: Transport | None,
    refresh: bool,
) -> tuple[bytes, str]:
    if cache_path.exists() and not refresh:
        return _read_verified_cache(cache_path), "cache"
    _authorise(url, allow_external_egress)
    # Explicit authorisation is proven before even resolving a custom/default
    # transport, making a denial non-vacuously incapable of network access.
    transport = transport or _default_transport
    body = transport(url)
    if not isinstance(body, bytes) or not body:
        raise CoordinateValidationError(f"{url}: transport returned no bytes")
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    temporary = cache_path.with_suffix(cache_path.suffix + ".tmp")
    temporary.write_bytes(body)
    temporary.replace(cache_path)
    digest = hashlib.sha256(body).hexdigest()
    cache_path.with_suffix(cache_path.suffix + ".sha256").write_text(digest + "\n", encoding="ascii")
    return body, "retrieved"


def fetch_rcsb_mmcif(
    pdb_id: str,
    *,
    allow_external_egress: bool = False,
    transport: Transport | None = None,
    work_dir: str | Path = DEFAULT_WORK_DIR,
    refresh: bool = False,
) -> tuple[str, dict]:
    """Retrieve/cache a public RCSB mmCIF; return text plus byte provenance."""
    pdb_id = pdb_id.upper()
    if not _PDB_RE.fullmatch(pdb_id):
        raise CoordinateValidationError(f"invalid public PDB identifier: {pdb_id!r}")
    url = f"{RCSB_DOWNLOAD_ROOT}/{pdb_id}.cif"
    body, operation = _fetch_cached(
        url,
        Path(work_dir) / "coordinates" / f"{pdb_id}.cif",
        allow_external_egress=allow_external_egress,
        transport=transport,
        refresh=refresh,
    )
    digest = hashlib.sha256(body).hexdigest()
    try:
        text = body.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise CoordinateValidationError(f"{pdb_id}: mmCIF is not UTF-8") from exc
    return text, {
        "coordinate_sha256": digest,
        "operation": operation,
        "model_type": "experimental",
        "provider": "RCSB",
        "source_url": url,
        "licence": "CC0-1.0 (RCSB Protein Data Bank)",
    }


def _require_public_target(target: DomainTarget, seed: TargetSeed | None) -> None:
    curated = list((seed or load_seed()).records)
    if target not in curated:
        raise ExternalEgressDenied(
            f"external model retrieval accepts public curated target_domain_id values only: "
            f"{target.target_domain_id!r}"
        )


def fetch_alphafold_mmcif(
    target: DomainTarget,
    *,
    model_version: int = 4,
    allow_external_egress: bool = False,
    transport: Transport | None = None,
    work_dir: str | Path = DEFAULT_WORK_DIR,
    refresh: bool = False,
    seed: TargetSeed | None = None,
) -> tuple[str, dict]:
    """Retrieve an existing public AlphaFold2 model (not local inference)."""
    if not isinstance(model_version, int) or model_version < 1:
        raise CoordinateValidationError("AlphaFold model_version must be a positive integer")
    filename = f"AF-{target.accession}-F1-model_v{model_version}.cif"
    url = f"{ALPHAFOLD_DOWNLOAD_ROOT}/{filename}"
    cache_path = Path(work_dir) / "coordinates" / filename
    if not (cache_path.exists() and not refresh):
        _authorise(url, allow_external_egress)
    _require_public_target(target, seed)
    body, operation = _fetch_cached(
        url,
        cache_path,
        allow_external_egress=allow_external_egress,
        transport=transport,
        refresh=refresh,
    )
    digest = hashlib.sha256(body).hexdigest()
    try:
        text = body.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise CoordinateValidationError(f"{target.accession}: AlphaFold mmCIF is not UTF-8") from exc
    return text, {
        "coordinate_sha256": digest,
        "operation": "public_model_retrieval" if operation == "retrieved" else "cache",
        "model_type": "predicted",
        "provider": "alphafold2",
        "model_version": f"AlphaFold DB model_v{model_version}",
        "accession": target.accession,
        "source_url": url,
        "licence": "CC-BY-4.0 (AlphaFold DB)",
        "retrieval_not_local_inference": True,
    }


def _cell(row: list[str | None], tags: dict[str, int], key: str) -> str:
    if key not in tags:
        return ""
    value = row[tags[key]]
    return "" if value in (None, "?", ".") else str(value)


def resolution_from_mmcif(text: str) -> float | None:
    """Deposited resolution, or explicit missing (never zero/infinity)."""
    try:
        block = gemmi.cif.read_string(text).sole_block()
    except Exception as exc:
        raise CoordinateValidationError(f"resolution metadata mmCIF parse failed: {exc}") from exc
    values = []
    for category in ("_refine.", "_em_3d_reconstruction."):
        table = block.find_mmcif_category(category)
        tags = {tag.split(".")[1]: index for index, tag in enumerate(table.tags)}
        key = "ls_d_res_high" if category == "_refine." else "resolution"
        for row in table:
            value = _cell(row, tags, key)
            if value:
                values.append(value)
    if not values:
        return None
    if len(set(values)) != 1:
        raise CoordinateValidationError(f"ambiguous deposited resolution values: {values}")
    try:
        resolution = float(values[0])
    except ValueError as exc:
        raise CoordinateValidationError(f"malformed deposited resolution: {values[0]!r}") from exc
    if not math.isfinite(resolution) or resolution <= 0:
        raise CoordinateValidationError(f"invalid deposited resolution: {resolution}")
    return resolution


def model_from_mmcif(
    text: str,
    *,
    target: DomainTarget,
    chain_label: str,
    provenance: Mapping[str, object],
    pdb_id: str | None = None,
    numbering: str = "struct_ref_seq",
    require_complete_domain: bool = False,
    pocket_positions: Iterable[int] | None = None,
) -> CoordinateModel:
    """Validate one model against curated UniProt boundaries and sequence."""
    required_provenance = {"coordinate_sha256", "provider", "model_type", "source_url", "licence"}
    if not required_provenance <= set(provenance):
        raise CoordinateValidationError(
            f"coordinate provenance is incomplete: missing {sorted(required_provenance - set(provenance))}"
        )
    digest = hashlib.sha256(text.encode("utf-8")).hexdigest()
    if digest != provenance["coordinate_sha256"]:
        raise CoordinateValidationError("model coordinate hash contradicts supplied mmCIF bytes")
    if provenance["model_type"] not in ("experimental", "predicted"):
        raise CoordinateValidationError("model_type must be experimental or predicted")
    if numbering not in ("struct_ref_seq", "uniprot", "domain_relative"):
        raise CoordinateValidationError(f"unsupported residue numbering convention: {numbering}")
    entry = parse_mmcif(pdb_id or str(provenance.get("accession", "MODEL")), text)
    if chain_label not in entry.chains:
        raise CoordinateValidationError(f"{entry.pdb_id}: model chain {chain_label!r} is absent")
    chain = entry.chains[chain_label]
    residues: dict[int, CoordinateResidue] = {}
    for label_seq, (comp_id, _coordinates) in sorted(chain.residues.items()):
        if numbering == "struct_ref_seq":
            segments = entry.ref_seq_segments.get(chain_label, [])
            matching = [s for s in segments if s.label_begin <= label_seq <= s.label_end]
            if not matching:
                continue  # expression tags/outside-domain residues stay explicit by omission
            if len(matching) != 1 or matching[0].accession != target.accession or matching[0].has_insertion:
                raise CoordinateValidationError(
                    f"{entry.pdb_id}/{chain_label}/{label_seq}: ambiguous or wrong-accession UniProt mapping"
                )
            position = matching[0].db_begin + label_seq - matching[0].label_begin
        elif numbering == "uniprot":
            position = label_seq
        else:
            # Local whole-domain predictions number their first curated
            # residue 1, irrespective of the domain's UniProt start.
            if not 1 <= label_seq <= len(target.domain_sequence):
                raise CoordinateValidationError(
                    f"{entry.pdb_id}/{chain_label}/{label_seq}: domain-relative label outside "
                    f"1..{len(target.domain_sequence)}; predicted residue outside curated domain"
                )
            position = target.start + label_seq - 1
        if not target.start <= position <= target.end:
            if require_complete_domain:
                raise CoordinateValidationError(
                    f"{entry.pdb_id}/{chain_label}/{label_seq}: predicted residue outside curated domain"
                )
            continue
        domain_position = position - target.start + 1
        if domain_position in residues:
            raise CoordinateValidationError(
                f"{entry.pdb_id}/{chain_label}/{label_seq}: duplicate mapping to domain position {domain_position}"
            )
        observed = AA3_TO_1.get(comp_id)
        if observed is None or observed != target.domain_sequence[domain_position - 1]:
            raise CoordinateValidationError(
                f"{entry.pdb_id}/{chain_label}/{label_seq}: {comp_id} contradicts curated "
                f"{target.domain_sequence[domain_position - 1]} at {target.accession}:{position}"
            )
        atom_records = tuple(chain.named_atoms(label_seq))
        if not atom_records or any(not atom.atom_name for atom in atom_records):
            raise CoordinateValidationError(f"{entry.pdb_id}/{label_seq}: named atom coordinates are missing")
        residues[domain_position] = CoordinateResidue(
            domain_position=domain_position,
            residue_name=comp_id,
            atoms=atom_records,
            label_seq=label_seq,
            uniprot_position=position,
        )
    missing = sorted(set(range(1, len(target.domain_sequence) + 1)) - set(residues))
    if require_complete_domain and missing:
        raise CoordinateValidationError(
            f"{entry.pdb_id}/{chain_label}: predicted model lacks {len(missing)} curated domain "
            f"residues (first missing positions {missing[:10]})"
        )
    if not residues:
        raise CoordinateValidationError(f"{entry.pdb_id}/{chain_label}: no curated-domain coordinates")
    model_provenance = dict(provenance)
    model_provenance.update({
        "pdb_id": entry.pdb_id if provenance["model_type"] == "experimental" else None,
        "chain_label": chain_label,
        "chain_auth": chain.auth_asym,
        "model": 1,
        "target_domain_id": target.target_domain_id,
        "numbering": numbering,
        "curated_domain_positions_observed": len(residues),
        "curated_domain_length": len(target.domain_sequence),
    })
    plddt_summary = _plddt_summary(residues, pocket_positions, provenance)
    return CoordinateModel(
        target=target,
        residues=residues,
        provenance=model_provenance,
        resolution_angstrom=(resolution_from_mmcif(text) if provenance["model_type"] == "experimental" else None),
        pocket_plddt=plddt_summary,
    )


def _plddt_summary(
    residues: Mapping[int, CoordinateResidue],
    pocket_positions: Iterable[int] | None,
    provenance: Mapping[str, object],
) -> dict:
    if provenance["model_type"] == "experimental":
        return {}
    positions = sorted(set(pocket_positions or residues))
    missing = sorted(set(positions) - set(residues))
    if missing:
        raise CoordinateValidationError(f"predicted pocket positions are absent: {missing}")
    values = []
    for position in positions:
        ca = residues[position].atom("CA")
        if ca is None or ca.b_factor is None or not math.isfinite(ca.b_factor):
            raise CoordinateValidationError(
                f"predicted model lacks finite per-residue pLDDT at domain position {position}"
            )
        if not 0.0 <= ca.b_factor <= 100.0:
            raise CoordinateValidationError(f"pLDDT outside [0,100] at domain position {position}")
        values.append(ca.b_factor)
    if not values:
        raise CoordinateValidationError("predicted pocket has no pLDDT observations")
    return {
        "metric": "CA_B_iso_or_equiv_pLDDT",
        "position_scope": "aligned_pocket" if pocket_positions is not None else "curated_domain",
        "count": len(values),
        "minimum": min(values),
        "mean": sum(values) / len(values),
        "median": statistics.median(values),
        "positions": positions,
    }


def select_experimental_model(
    target: DomainTarget,
    candidates: Iterable[Mapping[str, object]],
    *,
    required_domain_positions: Iterable[int],
    mmcif_loader: Callable[[str], tuple[str, Mapping[str, object]]],
) -> tuple[CoordinateModel, dict]:
    """Rank usable coverage, then resolution, then stable PDB/chain identity."""
    required = set(required_domain_positions)
    if not required:
        raise CoordinateValidationError("experimental model selection needs pocket positions")
    unique = {
        (str(row["pdb_id"]).upper(), str(row["domain_chain_label"])): row
        for row in candidates
        if row.get("target_domain_id") == target.target_domain_id
        and row.get("domain_chain_label")
    }
    if not unique:
        raise CoordinateValidationError(f"{target.target_domain_id}: no mapped experimental candidates")
    evaluated = []
    failures = []
    for (pdb_id, chain_label), row in sorted(unique.items()):
        try:
            text, provenance = mmcif_loader(pdb_id)
            model = model_from_mmcif(
                text,
                target=target,
                chain_label=chain_label,
                provenance=provenance,
                pdb_id=pdb_id,
            )
            covered = sum(
                position in model.residues and model.residues[position].atom("CA") is not None
                for position in required
            )
            coverage = covered / len(required)
            evaluated.append((model, coverage, pdb_id, chain_label))
        except Exception as exc:
            failures.append(f"{pdb_id}/{chain_label}: {type(exc).__name__}: {exc}")
    usable = [row for row in evaluated if row[1] > 0.0]
    if not usable:
        raise CoordinateValidationError(
            f"{target.target_domain_id}: no experimental model has pocket CA coverage; "
            + "; ".join(failures)
        )
    model, coverage, pdb_id, chain_label = min(
        usable,
        key=lambda row: (
            -row[1],
            row[0].resolution_angstrom is None,
            row[0].resolution_angstrom if row[0].resolution_angstrom is not None else 0.0,
            row[2],
            row[3],
        ),
    )
    return model, {
        "selection_rule": "max_pocket_CA_coverage_then_resolution_missing_last_then_PDB_chain",
        "pocket_CA_coverage": coverage,
        "selected": f"{pdb_id}/{chain_label}",
        "evaluated_candidates": [
            {
                "pdb_id": candidate_pdb,
                "chain_label": candidate_chain,
                "pocket_CA_coverage": candidate_coverage,
                "resolution_angstrom": candidate_model.resolution_angstrom,
            }
            for candidate_model, candidate_coverage, candidate_pdb, candidate_chain in sorted(
                evaluated, key=lambda row: (row[2], row[3])
            )
        ],
        "rejected_candidates": failures,
    }


def ingest_local_prediction_bundle(
    bundle_directory: str | Path,
    target: DomainTarget,
    *,
    seed: TargetSeed | None = None,
) -> CoordinateModel:
    """Ingest a provenance-complete local Boltz/Chai prediction, without transport."""
    _require_public_target(target, seed)
    directory = Path(bundle_directory)
    try:
        manifest = json.loads((directory / "prediction_manifest.json").read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise CoordinateValidationError(f"local prediction manifest is unreadable/invalid: {exc}") from exc
    required = {
        "provider", "model_version", "target_domain_id", "accession", "start", "end",
        "domain_sequence", "chain_label", "numbering", "coordinate_file", "coordinate_sha256",
        "source_licence", "generation", "coordinate_format",
    }
    missing = sorted(required - set(manifest))
    if missing:
        raise CoordinateValidationError(f"local prediction manifest missing: {missing}")
    if manifest["provider"] not in ("boltz", "chai1"):
        raise CoordinateValidationError("local prediction provider must be boltz or chai1")
    expected_identity = (
        target.target_domain_id, target.accession, target.start, target.end, target.domain_sequence,
    )
    observed_identity = (
        manifest["target_domain_id"], manifest["accession"], manifest["start"], manifest["end"],
        manifest["domain_sequence"],
    )
    if observed_identity != expected_identity:
        raise CoordinateValidationError("local prediction target identity contradicts curated domain")
    if manifest["numbering"] not in ("struct_ref_seq", "uniprot", "domain_relative"):
        raise CoordinateValidationError("local prediction numbering is not explicitly supported")
    if manifest["coordinate_format"] != "mmcif":
        raise CoordinateValidationError("local prediction bundle must contain mmCIF coordinates")
    generation = manifest["generation"]
    if not isinstance(generation, Mapping) or not all(generation.get(field) for field in (
        "mode", "command", "generated_at", "model_source",
    )) or generation["mode"] != "local_inference":
        raise CoordinateValidationError("local prediction generation provenance is incomplete")
    coordinate_path = directory / manifest["coordinate_file"]
    if coordinate_path.parent != directory:
        raise CoordinateValidationError("prediction coordinate path must remain inside its bundle")
    try:
        body = coordinate_path.read_bytes()
        text = body.decode("utf-8")
    except (OSError, UnicodeDecodeError) as exc:
        raise CoordinateValidationError(f"local prediction coordinates unreadable: {exc}") from exc
    actual_hash = hashlib.sha256(body).hexdigest()
    if actual_hash != manifest["coordinate_sha256"]:
        raise CoordinateValidationError("local prediction coordinate content hash mismatch")
    provenance = {
        "coordinate_sha256": actual_hash,
        "operation": "local_inference",
        "model_type": "predicted",
        "provider": manifest["provider"],
        "model_version": manifest["model_version"],
        "accession": target.accession,
        "source_url": f"local-bundle://{directory.name}/prediction_manifest.json",
        "licence": manifest["source_licence"],
        "generation": generation,
        "retrieval_not_local_inference": False,
    }
    return model_from_mmcif(
        text,
        target=target,
        chain_label=manifest["chain_label"],
        provenance=provenance,
        numbering=manifest["numbering"],
        require_complete_domain=True,
    )
