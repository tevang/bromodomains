"""Tabular input model (design decision 1).

Ingest consumes structured tabular input — CSV exports of screening
reports/plate tables, or in-memory records built directly. The record
contract is the capability's public input surface; no PDF parsing exists
in this host (the prompt's ``pdf-explore`` skill does not exist, so raw
reports must be exported to CSV beforehand — recorded in design.md).

- :class:`ScreenObservation` — one screened fragment: plate, well,
  smiles, library, experiment_type, deconvolution_status plus the
  nullable measurement fields mixture_id, csp_ppm, kd_mm,
  kd_uncertainty_mm, dtm_c.
- :class:`ScreenBatch` — one campaign batch (one library x one domain x
  one experiment read): batch_id, target (accession or
  ``<UniProt>:<start>-<end>``, optionally disambiguated by organism),
  cutoff_ppm, screened_at, description, the optional TSA hit-call
  cutoff dtm_cutoff_c, and the observations.

Validation is fail-loudly and names plate/well for row-level problems
(spec/task 1.1); mixture_id is required whenever
deconvolution_status=pre (design risk section: ingest fails the row
rather than guessing membership).
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass

from .errors import ScreenRowError, ScreenValidationError

#: Allowed values for ``ScreenObservation.deconvolution_status``.
DECONVOLUTION_STATUSES = ("pre", "post")


def _well_label(plate: object, well: object) -> str:
    """Human label identifying a row even when plate/well are missing."""
    parts = [str(p).strip() for p in (plate, well) if isinstance(p, str) and p.strip()]
    return " ".join(parts) if parts else "<unidentifiable row>"


@dataclass(frozen=True)
class ScreenObservation:
    """One screened fragment observation (design decision 1).

    Required identity/provenance fields are non-empty strings;
    ``deconvolution_status`` is normalised to lowercase ``"pre"`` /
    ``"post"``. Measurement fields are nullable so the same record type
    carries primary reads (csp_ppm only), pre-deconvolution mixture
    members (csp_ppm + mixture_id), TSA reads (dtm_c, the
    melting-temperature shift in °C), and orthogonal follow-ups (kd_mm,
    optionally with kd_uncertainty_mm). At ingest an observation must
    carry at least one of csp_ppm / kd_mm / dtm_c — a
    direct_measurement row without its continuous observable is
    rejected by the ledger, so ingest fails such rows loudly first,
    naming plate/well.
    """

    plate: str
    well: str
    smiles: str
    library: str
    experiment_type: str
    deconvolution_status: str
    mixture_id: str | None = None
    csp_ppm: float | None = None
    kd_mm: float | None = None
    kd_uncertainty_mm: float | None = None
    dtm_c: float | None = None

    def __post_init__(self) -> None:
        label = _well_label(self.plate, self.well)

        def fail(message: str) -> None:
            raise ScreenRowError(f"{label}: {message}")

        for field in ("plate", "well", "smiles", "library", "experiment_type"):
            value = getattr(self, field)
            if not isinstance(value, str) or not value.strip():
                fail(f"{field} is required (non-empty string)")

        status = self.deconvolution_status
        if not isinstance(status, str) or status.strip().casefold() not in DECONVOLUTION_STATUSES:
            fail(
                f"deconvolution_status must be one of {DECONVOLUTION_STATUSES},"
                f" got {status!r}"
            )
        object.__setattr__(self, "deconvolution_status", status.strip().casefold())

        if self.deconvolution_status == "pre" and not (
            isinstance(self.mixture_id, str) and self.mixture_id.strip()
        ):
            fail(
                "mixture_id is required when deconvolution_status=pre"
                " (ingest never guesses mixture membership)"
            )

        for field in ("csp_ppm", "kd_mm", "kd_uncertainty_mm", "dtm_c"):
            value = getattr(self, field)
            if value is None:
                continue
            if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
                fail(f"{field} must be a finite number, got {value!r}")
            object.__setattr__(self, field, float(value))

        if self.kd_mm is not None and self.kd_mm <= 0:
            fail(f"kd_mm must be positive (a dissociation constant), got {self.kd_mm!r}")
        if self.kd_uncertainty_mm is not None:
            if self.kd_mm is None:
                fail("kd_uncertainty_mm requires kd_mm")
            if self.kd_uncertainty_mm < 0:
                fail(f"kd_uncertainty_mm must be >= 0, got {self.kd_uncertainty_mm!r}")

    @property
    def well_label(self) -> str:
        """``"<plate> <well>"`` label used in errors and provenance."""
        return _well_label(self.plate, self.well)


@dataclass(frozen=True)
class ScreenBatch:
    """One screening campaign batch: one library x one domain x one read.

    ``target`` is a resolveable mention — a UniProt accession, a gene
    name, or an explicit ``<UniProt>:<start>-<end>`` domain identity
    (required when the protein carries more than one bromodomain, since
    ingest never guesses which domain was assayed); ``organism``
    optionally disambiguates cross-species mentions. ``dtm_cutoff_c``
    is the optional TSA hit-call cutoff in °C (design decision 2): when
    omitted, ΔTm rows record the observable as inconclusive with no
    threshold — no TSA hit-call semantics are in force.
    """

    batch_id: str
    target: str
    cutoff_ppm: float
    screened_at: str
    observations: tuple[ScreenObservation, ...]
    dtm_cutoff_c: float | None = None
    organism: str | None = None
    description: str | None = None

    def __init__(
        self,
        *,
        batch_id: str,
        target: str,
        cutoff_ppm: float,
        screened_at: str,
        observations: Sequence[ScreenObservation],
        dtm_cutoff_c: float | None = None,
        organism: str | None = None,
        description: str | None = None,
    ) -> None:
        if not isinstance(batch_id, str) or not batch_id.strip():
            raise ScreenValidationError("batch_id is required (non-empty string)")
        if not isinstance(target, str) or not target.strip():
            raise ScreenValidationError("target is required (non-empty string)")
        if (
            isinstance(cutoff_ppm, bool)
            or not isinstance(cutoff_ppm, (int, float))
            or not math.isfinite(cutoff_ppm)
            or cutoff_ppm <= 0
        ):
            raise ScreenValidationError(
                f"cutoff_ppm must be a positive finite number, got {cutoff_ppm!r}"
            )
        if dtm_cutoff_c is not None and (
            isinstance(dtm_cutoff_c, bool)
            or not isinstance(dtm_cutoff_c, (int, float))
            or not math.isfinite(dtm_cutoff_c)
            or dtm_cutoff_c <= 0
        ):
            raise ScreenValidationError(
                f"dtm_cutoff_c must be a positive finite number when"
                f" supplied, got {dtm_cutoff_c!r}"
            )
        if not isinstance(screened_at, str) or not screened_at.strip():
            raise ScreenValidationError(
                "screened_at is required (ISO date of the screen, non-empty string)"
            )
        observations = tuple(observations)
        if not observations:
            raise ScreenValidationError(
                f"batch {batch_id!r} has no observations; nothing to ingest"
            )
        for obs in observations:
            if not isinstance(obs, ScreenObservation):
                raise ScreenValidationError(
                    f"batch {batch_id!r}: observations must be ScreenObservation"
                    f" records, got {type(obs).__name__}"
                )
        object.__setattr__(self, "batch_id", batch_id.strip())
        object.__setattr__(self, "target", target.strip())
        object.__setattr__(self, "cutoff_ppm", float(cutoff_ppm))
        object.__setattr__(
            self, "dtm_cutoff_c",
            None if dtm_cutoff_c is None else float(dtm_cutoff_c),
        )
        object.__setattr__(self, "screened_at", screened_at.strip())
        object.__setattr__(self, "observations", observations)
        object.__setattr__(self, "organism", organism)
        object.__setattr__(self, "description", description)
