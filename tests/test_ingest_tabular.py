"""Task 1.2 — tabular contract and CSV loader tests."""

from __future__ import annotations

import pytest

from bromodomain_triage.ingest import (
    ScreenBatch,
    ScreenRowError,
    ScreenValidationError,
    load_screen_csv,
    parse_plate_well,
)
from bromodomain_triage.ingest.model import ScreenObservation

BATCH_KWARGS = {
    "batch_id": "DSI-2026-01",
    "target": "Q5A4W8:383-494",
    "cutoff_ppm": 0.10,
    "screened_at": "2026-01-20",
}

HEADER = (
    "plate,well,smiles,library,mixture_id,csp_ppm,kd_mm,kd_uncertainty_mm,"
    "experiment_type,deconvolution_status"
)


def _write_csv(tmp_path, rows: list[str], header: str = HEADER):
    path = tmp_path / "campaign.csv"
    path.write_text(header + "\n" + "\n".join(rows) + "\n", encoding="utf-8")
    return path


# -- 1:1 column mapping -------------------------------------------------------


def test_column_mapping_loads_all_fields(tmp_path):
    path = _write_csv(
        tmp_path,
        [
            "Plate 1,A1,CCO,DSI-poised Enamine,M12,0.142,,,15N-HSQC,pre",
            "Plate 1,A2,c1ccncc1,DSI-poised Enamine,,0.021,1.138,0.124,15N-HSQC,post",
        ],
    )
    batch = load_screen_csv(path, **BATCH_KWARGS)
    assert batch.batch_id == "DSI-2026-01"
    assert batch.target == "Q5A4W8:383-494"
    assert batch.cutoff_ppm == 0.10
    assert batch.screened_at == "2026-01-20"
    first, second = batch.observations
    assert first.plate == "Plate 1" and first.well == "A1"
    assert first.smiles == "CCO" and first.library == "DSI-poised Enamine"
    assert first.mixture_id == "M12" and first.csp_ppm == 0.142
    assert first.kd_mm is None and first.kd_uncertainty_mm is None
    assert first.experiment_type == "15N-HSQC" and first.deconvolution_status == "pre"
    assert second.mixture_id is None  # blank cell reads as None
    assert second.csp_ppm == 0.021
    assert second.kd_mm == 1.138 and second.kd_uncertainty_mm == 0.124
    assert second.deconvolution_status == "post"


def test_optional_columns_may_be_absent(tmp_path):
    path = _write_csv(
        tmp_path,
        ["Plate 1,A1,CCO,DSI-poised Enamine,0.021,15N-HSQC,post"],
        header="plate,well,smiles,library,csp_ppm,experiment_type,deconvolution_status",
    )
    (obs,) = load_screen_csv(path, **BATCH_KWARGS).observations
    assert obs.mixture_id is None and obs.kd_mm is None
    assert obs.kd_uncertainty_mm is None


def test_header_matching_is_case_insensitive_and_stripped(tmp_path):
    path = _write_csv(
        tmp_path,
        ["Plate 1,A1,CCO,Lib,,0.021,15N-HSQC,post"],
        header=" Plate , WELL ,SMILES,Library,mixture_id,csp_ppm,EXPERIMENT_TYPE,Deconvolution_Status",
    )
    (obs,) = load_screen_csv(path, **BATCH_KWARGS).observations
    assert (obs.plate, obs.well) == ("Plate 1", "A1")
    assert obs.experiment_type == "15N-HSQC"
    assert obs.deconvolution_status == "post"


# -- required-field failures name plate/well -----------------------------------


def test_missing_smiles_fails_naming_plate_well(tmp_path):
    path = _write_csv(
        tmp_path,
        ["Plate 7,B3,,DSI-poised Enamine,,0.021,,,15N-HSQC,post"],
    )
    with pytest.raises(ScreenRowError, match=r"Plate 7 B3: smiles is required"):
        load_screen_csv(path, **BATCH_KWARGS)


def test_pre_deconvolution_requires_mixture_id_naming_plate_well(tmp_path):
    path = _write_csv(
        tmp_path,
        ["Plate 7,B3,CCO,DSI-poised Enamine,,0.142,,,15N-HSQC,pre"],
    )
    with pytest.raises(
        ScreenRowError, match=r"Plate 7 B3: mixture_id is required"
    ):
        load_screen_csv(path, **BATCH_KWARGS)


def test_missing_required_column_names_the_column(tmp_path):
    path = _write_csv(
        tmp_path,
        ["Plate 7,B3,CCO,DSI-poised Enamine,0.021,post"],
        header="plate,well,smiles,library,csp_ppm,deconvolution_status",
    )
    with pytest.raises(ScreenValidationError, match="experiment_type"):
        load_screen_csv(path, **BATCH_KWARGS)


def test_missing_plate_well_or_hit_column(tmp_path):
    path = _write_csv(
        tmp_path,
        ["CCO,DSI-poised Enamine,0.021,15N-HSQC,post"],
        header="smiles,library,csp_ppm,experiment_type,deconvolution_status",
    )
    with pytest.raises(ScreenValidationError, match="plate"):
        load_screen_csv(path, **BATCH_KWARGS)


def test_malformed_row_rejected_naming_plate_well(tmp_path):
    path = _write_csv(
        tmp_path,
        ["Plate 7,B3,CCO,DSI-poised Enamine,,not-a-number,,,15N-HSQC,post"],
    )
    with pytest.raises(ScreenRowError) as exc_info:
        load_screen_csv(path, **BATCH_KWARGS)
    message = str(exc_info.value)
    assert "Plate 7" in message and "B3" in message
    assert "not-a-number" in message


def test_bad_deconvolution_status_rejected(tmp_path):
    path = _write_csv(
        tmp_path,
        ["Plate 7,B3,CCO,DSI-poised Enamine,,0.02,,,15N-HSQC,maybe"],
    )
    with pytest.raises(ScreenRowError, match="deconvolution_status"):
        load_screen_csv(path, **BATCH_KWARGS)


def test_kd_uncertainty_without_kd_rejected(tmp_path):
    path = _write_csv(
        tmp_path,
        ["Plate 7,B3,CCO,DSI-poised Enamine,,0.02,,0.1,15N-HSQC,post"],
    )
    with pytest.raises(ScreenRowError, match="kd_uncertainty_mm requires kd_mm"):
        load_screen_csv(path, **BATCH_KWARGS)


def test_empty_csv_rejected(tmp_path):
    path = _write_csv(tmp_path, [])
    with pytest.raises(ScreenValidationError, match="no observations"):
        load_screen_csv(path, **BATCH_KWARGS)


# -- TSA ΔTm column (review finding F5) -----------------------------------------

HEADER_WITH_DTM = (
    "plate,well,smiles,library,mixture_id,csp_ppm,kd_mm,kd_uncertainty_mm,"
    "dtm_c,experiment_type,deconvolution_status"
)


def test_dtm_column_and_batch_cutoff_load(tmp_path):
    path = _write_csv(
        tmp_path,
        [
            "Plate 1,A1,CCO,Lib,,,1.138,0.124,,SPR,post",
            "Plate 1,A2,CCO,Lib,,,,,2.3,TSA,post",
        ],
        header=HEADER_WITH_DTM,
    )
    batch = load_screen_csv(path, dtm_cutoff_c=1.0, **BATCH_KWARGS)
    assert batch.dtm_cutoff_c == 1.0
    spr, tsa = batch.observations
    assert spr.dtm_c is None and spr.kd_mm == 1.138
    assert tsa.dtm_c == 2.3 and tsa.csp_ppm is None and tsa.kd_mm is None


# -- duplicate (plate, well, observable) rejection (review finding F7) -----------

DUPLICATE_HEADER = (
    "plate,well,smiles,library,csp_ppm,kd_mm,experiment_type,deconvolution_status"
)


def test_duplicate_line_rejected_naming_plate_well(tmp_path):
    """The same export line twice would double-populate the ledger —
    reject the repeated (plate, well, observable) key (F7)."""
    path = _write_csv(
        tmp_path,
        [
            "Plate 1,A1,CCO,Lib,0.021,,15N-HSQC,post",
            "Plate 1,A2,c1ccncc1,Lib,0.050,,15N-HSQC,post",
            "Plate 1,A1,CCO,Lib,0.021,,15N-HSQC,post",  # duplicate of row 2
        ],
        header=DUPLICATE_HEADER,
    )
    with pytest.raises(ScreenRowError) as exc_info:
        load_screen_csv(path, **BATCH_KWARGS)
    message = str(exc_info.value)
    assert "duplicate" in message and "csp_ppm" in message
    assert "Plate 1" in message and "A1" in message  # plate/well named


def test_followup_observable_repeating_plate_well_is_allowed(tmp_path):
    """A KD follow-up legitimately repeats (plate, well) under a
    DIFFERENT observable — the deduplication key includes the kind."""
    path = _write_csv(
        tmp_path,
        [
            "Plate 1,A1,CCO,Lib,0.142,,15N-HSQC,post",
            "Plate 1,A1,CCO,Lib,,1.138,SPR,post",
        ],
        header=DUPLICATE_HEADER,
    )
    batch = load_screen_csv(path, **BATCH_KWARGS)
    assert len(batch.observations) == 2


# -- dossier-style "Plate 4 B5" naming -----------------------------------------


def test_parse_plate_well_dossier_naming():
    assert parse_plate_well("Plate 4 B5") == ("Plate 4", "B5")
    assert parse_plate_well("Plate 11 D6") == ("Plate 11", "D6")


@pytest.mark.parametrize("bad", ["Plate4B5", "Plate 4", "", "B5"])
def test_parse_plate_well_rejects_unparseable_names(bad):
    with pytest.raises(ScreenValidationError, match="plate/well"):
        parse_plate_well(bad)


def test_hit_column_maps_to_plate_and_well(tmp_path):
    path = _write_csv(
        tmp_path,
        ["Plate 4 B5,COCC(=O)NC1=CC=CC(NC(C)=O)=C1,DSI-poised Enamine,0.142,15N-HSQC,post"],
        header="hit,smiles,library,csp_ppm,experiment_type,deconvolution_status",
    )
    (obs,) = load_screen_csv(path, **BATCH_KWARGS).observations
    assert (obs.plate, obs.well) == ("Plate 4", "B5")


# -- model validation -----------------------------------------------------------


def test_observation_rejects_nonpositive_kd():
    with pytest.raises(ScreenRowError, match="kd_mm must be positive"):
        ScreenObservation(
            plate="Plate 1",
            well="A1",
            smiles="CCO",
            library="lib",
            experiment_type="ITC",
            deconvolution_status="post",
            kd_mm=0.0,
        )


def test_observation_normalises_deconvolution_status_case():
    obs = ScreenObservation(
        plate="Plate 1",
        well="A1",
        smiles="CCO",
        library="lib",
        experiment_type="ITC",
        deconvolution_status="PRE",
        mixture_id="M1",
    )
    assert obs.deconvolution_status == "pre"


def test_batch_rejects_zero_cutoff_and_empty_observations():
    obs_kwargs = {
        "plate": "P",
        "well": "A1",
        "smiles": "CCO",
        "library": "lib",
        "experiment_type": "15N-HSQC",
        "deconvolution_status": "post",
    }
    with pytest.raises(ScreenValidationError, match="cutoff_ppm"):
        ScreenBatch(
            batch_id="b",
            target="Q5A4W8:383-494",
            cutoff_ppm=0.0,
            screened_at="2026-01-20",
            observations=[ScreenObservation(**obs_kwargs)],
        )
    with pytest.raises(ScreenValidationError, match="no observations"):
        ScreenBatch(
            batch_id="b",
            target="Q5A4W8:383-494",
            cutoff_ppm=0.1,
            screened_at="2026-01-20",
            observations=[],
        )
