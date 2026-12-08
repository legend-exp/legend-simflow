from __future__ import annotations

import sys
from pathlib import Path

import dbetto.utils
import lh5
import numpy as np
import pytest
from lgdo import Array, Scalar, Struct
from scipy.stats import norm

from legendsimflow.psl import validate_ssd_scan_grid
from legendsimflow.scripts import extract_drift_time_psl_tuning

# a germanium detector of the mock array built by the legend_gdml_path fixture
DETECTOR = "V00001A"


@pytest.fixture
def make_psl_scan(tmp_path):
    out = {}
    ideal_psl = str(tmp_path / "outputs" / "l200-p16-r008-ssc-ideal_psl.lh5")

    for sidx, _slope in enumerate(np.linspace(-1.0, 1.0, 3)):
        out[f"slope_{sidx}"] = {}
        for didx, _depv in enumerate(np.linspace(500, 800, 3)):
            t = np.arange(5000)
            wfs = []
            # Gaussian PDF
            for mu in np.linspace(0, 1990, 200):
                wfs.append(np.cumsum(norm.pdf(t, loc=mu, scale=100)))
                wfs[-1] /= wfs[-1][-1]  # normalize to 1 at the end of the waveform

            wfs = np.array(wfs).reshape(20, 10, 5000)
            drift_time = np.linspace(0, 2000, 200).reshape(20, 10)

            r = np.linspace(0, 50, 20)
            z = np.linspace(0, 100, 10)
            Path(tmp_path / "outputs").mkdir(parents=True, exist_ok=True)

            out[f"slope_{sidx}"][f"dep_{didx}"] = Struct(
                {
                    "waveform_000_deg": Array(wfs),
                    "drift_time_000_deg": Array(drift_time),
                    "drift_time_045_deg": Array(drift_time),
                    "waveform_045_deg": Array(wfs),
                    "r": Array(r),
                    "z": Array(z),
                    "dt": Scalar(1.0),
                }
            )

    grid_info = {}
    grid_info["slope_min"] = Scalar(-1.0)
    grid_info["slope_step"] = Scalar(2.0 / 3)
    grid_info["dep_min"] = Scalar(500)
    grid_info["dep_step"] = Scalar(300 / 3)

    curve = {
        "model": Scalar("linear_boule"),
        "parameters": Struct({"a": Scalar(5.0), "b": Scalar(0.1)}),
        "detector_offset_in_mm": Scalar(80.0),
    }
    output = {
        "psl_scan": Struct(out),
        "grid_info": Struct(grid_info),
        "impurity_curve": Struct(curve),
    }

    lh5.write(Struct(output), DETECTOR, ideal_psl, wo_mode="of")

    return ideal_psl


@pytest.fixture
def make_elecmod(tmp_path):
    out = {DETECTOR: {"best_fit": {"sigma": 10, "tau": 50}}}
    dbetto.utils.write_dict(out, tmp_path / "elecmod.yaml")
    return tmp_path / "elecmod.yaml"


@pytest.mark.needs_remage
def test_drift_time_cli(
    tmp_path,
    monkeypatch,
    legend_stp_path,
    legend_gdml_path,
    make_psl_scan,
    make_elecmod,
):
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "extract-drift-time-psl-tuning",
            "--stp-files",
            str(legend_stp_path),
            "--drift-time-file",
            str(tmp_path / "outputs" / f"{DETECTOR}_drift_times.lh5"),
            "--hpge-detector",
            DETECTOR,
            "--psl-file",
            str(make_psl_scan),
            "--elecmod",
            str(make_elecmod),
            "--geom-file",
            str(legend_gdml_path),
            "--max-events",
            "100",
        ],
    )

    extract_drift_time_psl_tuning.main()

    # output must exist
    assert Path(tmp_path / "outputs" / f"{DETECTOR}_drift_times.lh5").exists()

    # check lh5 structure

    out = lh5.read(DETECTOR, str(tmp_path / "outputs" / f"{DETECTOR}_drift_times.lh5"))

    assert "energy" in out
    assert "psl_scan" in out
    assert "grid_info" in out
    assert "weight" in out
    assert out.impurity_curve.detector_offset_in_mm.value == 80.0

    assert all(
        len(out.psl_scan[s][d].drift_time.view_as("ak"))
        == len(out.energy.view_as("ak"))
        for s in out.psl_scan
        for d in out.psl_scan[s]
    )

    # check the grid is the same as the input psl scan
    psl_scan = lh5.read(DETECTOR, str(make_psl_scan))

    assert set(psl_scan.psl_scan.keys()) == set(out.psl_scan.keys())
    assert all(
        set(psl_scan.psl_scan[s].keys()) == set(out.psl_scan[s].keys())
        for s in psl_scan.psl_scan
    )

    assert validate_ssd_scan_grid(
        str(tmp_path / "outputs" / f"{DETECTOR}_drift_times.lh5"), DETECTOR
    )
