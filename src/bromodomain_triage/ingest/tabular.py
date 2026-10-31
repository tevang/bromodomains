"""CSV loader for screening-report exports (design decision 1).

The tabular contract maps columns 1:1 to :class:`ScreenObservation`
fields. Header matching is case-insensitive and surrounding whitespace
is ignored (real exports vary); unknown extra columns are ignored so a
wider export keeps loading. Column contract:

- ``smiles``, ``library``, ``experiment_type``, ``deconvolution_status``
  — required columns.
- ``plate`` + ``well`` — required columns; as a convenience a single
  ``hit`` column in the fixture dossier's naming style
  (``"Plate 4 B5"``) is accepted instead and split by
  :func:`parse_plate_well`.
- ``mixture_id``, ``csp_ppm``, ``kd_mm``, ``kd_uncertainty_mm``,
  ``dtm_c`` — optional columns; a missing column or a blank cell means
  ``None``.

Batch-level metadata (batch_id, target, cutoff_ppm, screened_at,
organism, description, dtm_cutoff_c) is supplied as loader arguments —
it is constant per campaign export and never belongs in per-row cells.

Row-level failures are fail-loudly: a malformed number, a blank
required field, or a pre-deconvolution member without mixture_id raises
:class:`ScreenValidationError` naming the CSV row and plate/well
(parsing delegates to :class:`ScreenObservation` for the field rules).
A repeated ``(plate, well, observable)`` key — the same line appearing
twice — is rejected the same way (review finding F7): without it the
duplicate would load twice and produce two identical ledger rows,
inflating counts. KD/ΔTm follow-up rows legitimately repeat plate/well
under a DIFFERENT observable, so the deduplication key includes the
observable kind.
"""

from __future__ import annotations

import csv
import re
from pathlib import Path

from .errors import ScreenRowError, ScreenValidationError
from .model import ScreenBatch, ScreenObservation

#: Required per-row columns other than plate/well (or the dossier-style
#: ``hit`` column they can be replaced by). Optional measurement columns
#: (mixture_id, csp_ppm, kd_mm, kd_uncertainty_mm, dtm_c) may be absent
#: entirely from the header — they then read as None for every row.
_REQUIRED_VALUE_COLUMNS = ("smiles", "library", "experiment_type", "deconvolution_status")

#: Per-row continuous-observable fields that make up the deduplication
#: key (review finding F7): repeating (plate, well, observable) means
#: the export holds the same line twice.
_OBSERVABLE_COLUMNS = ("csp_ppm", "kd_mm", "dtm_c")

#: Dossier hit naming: ``"Plate 4 B5"`` -> plate ``"Plate 4"``, well ``"B5"``
#: (design decision 1). The well is the trailing letter+digits token.
_HIT_NAME_RE = re.compile(r"^(?P<plate>.+?)\s+(?P<well>[A-Za-z]\d{1,2})$")


def parse_plate_well(text: str) -> tuple[str, str]:
    """Split a dossier-style hit name into ``(plate, well)``.

    ``"Plate 4 B5"`` maps to plate ``"Plate 4"``, well ``"B5"`` (design
    decision 1). Raises :class:`ScreenValidationError` naming the input
    when no trailing well coordinate is present.
    """
    if not isinstance(text, str) or not text.strip():
        raise ScreenValidationError(
            f"cannot parse plate/well from empty hit name {text!r}"
        )
    match = _HIT_NAME_RE.match(text.strip())
    if match is None:
        raise ScreenValidationError(
            f"cannot parse plate/well from hit name {text!r}; expected the"
            " fixture-dossier convention '<plate...> <well>', e.g. 'Plate 4 B5'"
        )
    return match.group("plate").strip(), match.group("well").strip()


def _normalise_header(fieldnames: list[str]) -> dict[str, str]:
    """Map normalised column name -> original header, rejecting duplicates."""
    out: dict[str, str] = {}
    for name in fieldnames:
        key = name.strip().casefold()
        if key in out:
            raise ScreenValidationError(
                f"duplicate CSV column after normalisation: {name!r} and {out[key]!r}"
            )
        out[key] = name
    return out


def load_screen_csv(
    path: str | Path,
    *,
    batch_id: str,
    target: str,
    cutoff_ppm: float,
    screened_at: str,
    organism: str | None = None,
    description: str | None = None,
    dtm_cutoff_c: float | None = None,
) -> ScreenBatch:
    """Load one campaign CSV export into a :class:`ScreenBatch`.

    Every cell-level problem fails the load with an error naming the CSV
    row number and (when derivable) the plate/well; nothing at all is
    ingested for a malformed export (the loader is pure — it never
    touches registry or ledger).
    """
    path = Path(path)
    with open(path, newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise ScreenValidationError(f"CSV export {path} has no header row")
        header = _normalise_header([str(f) for f in reader.fieldnames])

        has_plate_well = "plate" in header and "well" in header
        has_hit = "hit" in header
        if not has_plate_well and not has_hit:
            raise ScreenValidationError(
                f"CSV export {path} lacks plate/well columns; supply 'plate'"
                " and 'well', or a single dossier-style 'hit' column"
                " ('Plate 4 B5')"
            )
        missing_columns = [c for c in _REQUIRED_VALUE_COLUMNS if c not in header]
        if missing_columns:
            raise ScreenValidationError(
                f"CSV export {path} is missing required column(s):"
                f" {', '.join(missing_columns)} (contract maps columns 1:1"
                " to ScreenObservation fields)"
            )

        observations: list[ScreenObservation] = []
        # (plate, well, observable-kind) -> first CSV row it was seen on,
        # so a duplicated line is rejected instead of double-ingested.
        seen_observation_keys: dict[tuple[str, str, str], int] = {}
        # Data rows start at 2 (header is row 1) for spreadsheet parity.
        for line_no, raw in enumerate(reader, start=2):
            row = {
                key: (value.strip() if isinstance(value, str) else value)
                for key, value in raw.items()
                if key is not None
            }

            def cell(name: str) -> str | None:
                value = row.get(header.get(name, ""))
                return value if value else None  # blank -> None

            plate, well = cell("plate"), cell("well")
            if has_hit and not (plate and well):
                hit = cell("hit")
                try:
                    plate, well = parse_plate_well(hit) if hit else (None, None)
                except ScreenValidationError as exc:
                    raise ScreenRowError(f"CSV row {line_no}: {exc}") from exc
            label = f"{plate or '?'} {well or '?'}"

            def cell_float(name: str) -> float | None:
                text = cell(name)
                if text is None:
                    return None
                try:
                    return float(text)
                except ValueError:
                    raise ScreenRowError(
                        f"CSV row {line_no} ({label}): column {name!r} must be"
                        f" a number, got {text!r}"
                    ) from None

            try:
                observation = ScreenObservation(
                    plate=plate or "",
                    well=well or "",
                    smiles=cell("smiles") or "",
                    library=cell("library") or "",
                    experiment_type=cell("experiment_type") or "",
                    deconvolution_status=cell("deconvolution_status") or "",
                    mixture_id=cell("mixture_id"),
                    csp_ppm=cell_float("csp_ppm"),
                    kd_mm=cell_float("kd_mm"),
                    kd_uncertainty_mm=cell_float("kd_uncertainty_mm"),
                    dtm_c=cell_float("dtm_c"),
                )
            except ScreenRowError as exc:
                raise ScreenRowError(f"CSV row {line_no}: {exc}") from exc
            # Reject the same line twice (review finding F7): a repeated
            # (plate, well, observable) key would double-populate the
            # ledger. The key carries the observable kind because a
            # follow-up read legitimately repeats plate/well under a
            # different observable.
            for kind in _OBSERVABLE_COLUMNS:
                if getattr(observation, kind) is None:
                    continue
                key = (observation.plate, observation.well, kind)
                first_seen = seen_observation_keys.get(key)
                if first_seen is not None:
                    raise ScreenRowError(
                        f"CSV row {line_no} ({observation.well_label}):"
                        f" duplicate {kind} measurement — (plate, well,"
                        " observable) was already read at CSV row"
                        f" {first_seen}; the export must not contain the"
                        " same line twice"
                    )
                seen_observation_keys[key] = line_no
            observations.append(observation)

    return ScreenBatch(
        batch_id=batch_id,
        target=target,
        cutoff_ppm=cutoff_ppm,
        screened_at=screened_at,
        observations=observations,
        dtm_cutoff_c=dtm_cutoff_c,
        organism=organism,
        description=description,
    )
