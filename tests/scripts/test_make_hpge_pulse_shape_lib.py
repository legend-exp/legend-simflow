from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

import dbetto
import lh5
import numpy as np
import pytest

from legendsimflow.psl import validate_ssd_scan_grid

testprod = Path(__file__).parent.parent / "dummyprod"
repo_root = Path(__file__).parent.parent.parent


@pytest.mark.needs_julia
@pytest.mark.skipif(shutil.which("julia") is None, reason="julia not installed")
def test_make_hpge_pulse_shape_lib_l200(tmp_path):
    psl_file = tmp_path / "V00001A-3500V-hpge-pulse-shape-lib.lh5"
    info_file = tmp_path / "V00001A-3500V-hpge-ssd-modeling.yaml"

    subprocess.run(
        [
            "julia",
            "--project=" + str(repo_root / "workflow/src/LegendSimflow.jl"),
            "--threads",
            "1",
            str(repo_root / "workflow/src/legendsimflow/scripts/make_hpge_psd_maps.jl"),
            "--detector",
            "V00001A",
            "--metadata",
            str(testprod / "legend-metadata"),
            "--opv",
            "3500",
            "--grid-size-in-mm",
            "10",
            "--refinement-limits",
            *["0.2", "0.1", "0.05", "0.02", "0.01"],
            "--padding",
            "3",
            "--impurity",
            str(testprod / "hpge-impurity.yaml"),
            "--output-file",
            str(psl_file),
            "--info-file",
            str(info_file),
        ],
        check=True,
        cwd=repo_root,
    )

    assert psl_file.exists(), "Pulse shape library LH5 file was not created"

    top_keys = lh5.ls(psl_file)
    assert "V00001A" in top_keys, f"Expected group 'V00001A' in LH5, got: {top_keys}"

    # tuned to the depletion voltage of the impurity file, not of the metadata
    info = dbetto.utils.load_dict(info_file)
    assert info["measured_depletion_voltage_in_V"] == 3000


@pytest.mark.needs_julia
@pytest.mark.skipif(shutil.which("julia") is None, reason="julia not installed")
def test_make_hpge_pulse_shape_lib_scan(tmp_path):
    psl_file = tmp_path / "V05261B-4200V-hpge-pulse-shape-scan-lib.lh5"

    subprocess.run(
        [
            "julia",
            "--project=" + str(repo_root / "workflow/src/LegendSimflow.jl"),
            "--threads",
            "1",
            str(
                repo_root
                / "workflow/src/legendsimflow/scripts/make_hpge_ideal_pulse_shape_lib_scan.jl"
            ),
            "--detector",
            "V05261B",
            "--metadata",
            str(testprod / "inputs"),
            "--opv",
            "4200",
            # refinement limits and padding: script defaults
            "--scan-settings",
            str(
                testprod
                / "inputs/simprod/config/pars/legend/geds/ssd/scan_settings.yaml"
            ),
            "--grid-size-in-mm",
            "12",
            "--output-file",
            str(psl_file),
        ],
        check=True,
        cwd=repo_root,
    )

    assert validate_ssd_scan_grid(str(psl_file), "V05261B")
    assert psl_file.exists(), "Pulse shape library LH5 file was not created"

    top_keys = lh5.ls(psl_file)

    assert "V05261B" in top_keys, f"Expected group 'V05261B' in LH5, got: {top_keys}"

    def names(group):
        return {key.rsplit("/", 1)[-1] for key in lh5.ls(psl_file, group)}

    # the scan grid is pinned by scan_settings.yaml, slope "-1:1:0" and
    # depv_shift "-500:450:-50", so both dimensions are two points wide
    assert names("V05261B/") == {"psl_scan", "grid_info", "impurity_curve"}
    assert names("V05261B/psl_scan/") == {"slope_0", "slope_1"}
    assert names("V05261B/psl_scan/slope_0/") == {"dep_0", "dep_1"}
    assert names("V05261B/psl_scan/slope_0/dep_0/") == {
        "r",
        "z",
        "dt",
        "waveform_000_deg",
        "waveform_045_deg",
        "impurity_scale",
    }

    # the impurity curve of the crystal metadata, before the slopes are applied
    curve = lh5.read("V05261B/impurity_curve", psl_file)
    assert curve["model"].value.decode() == "linear_exponential_boule"
    assert curve["detector_offset_in_mm"].value == 80
    assert curve["parameters"]["b"].value == pytest.approx(0.03898)

    r = np.asarray(lh5.read("V05261B/psl_scan/slope_0/dep_0/r", psl_file))
    # the step is rounded so that a whole number of steps fits the radius, so
    # it is only close to 12 mm. Steps below 1 um are the points at the axis
    # boundaries
    steps = np.diff(r)
    assert np.allclose(steps[steps > 1e-6], 0.012, rtol=0.1)

    def waveform(slope, dep):
        path = f"V05261B/psl_scan/slope_{slope}/dep_{dep}/waveform_000_deg"
        return np.asarray(lh5.read(path, psl_file))

    # the scan must move the simulation along both axes, otherwise it is
    # writing the same detector over and over. equal_nan is required: a quarter
    # of every map is the NaN padding outside the detector, and without it
    # array_equal is False even for a map compared against itself
    assert not np.array_equal(waveform(0, 0), waveform(1, 0), equal_nan=True), (
        "the impurity slope does not change the waveforms"
    )
    assert not np.array_equal(waveform(0, 0), waveform(0, 1), equal_nan=True), (
        "the depletion voltage does not change the waveforms"
    )

    # info holds the first point of each range, the depletion voltage as an
    # absolute value rather than a shift
    assert lh5.read("V05261B/grid_info/dep_min", psl_file).value == 4200 - 500
    assert lh5.read("V05261B/grid_info/slope_min", psl_file).value == -1
