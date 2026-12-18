from __future__ import annotations

import shutil
from collections.abc import Callable
from pathlib import Path

import dbetto
import lh5
import numpy as np
import pytest
from dbetto import AttrsDict, TextDB
from dspeed.vis import WaveformBrowser
from iminuit import Minuit
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from pygama.pargen import AoE_cal, energy_cal
from reboost.hpge.psd import _current_pulse_model as current_pulse_model
from scipy.stats import norm

from legendsimflow import hpge_pars


def test_fit():
    t = np.linspace(-1000, 2000, 3001)
    A = norm.pdf(t, loc=0, scale=50)

    res = hpge_pars.fit_currmod([t], [A])

    assert isinstance(res[2], np.ndarray)
    assert isinstance(res[3], np.ndarray)
    assert isinstance(res[4], np.ndarray)


def test_fit_multi():
    t = np.linspace(-1000, 2000, 3001)
    rng = np.random.default_rng(42)
    # Build three waveforms with slightly different amplitudes around a Gaussian
    waveforms = [
        norm.pdf(t, loc=0, scale=50) * (1.0 + 0.05 * rng.standard_normal())
        for _ in range(3)
    ]

    res = hpge_pars.fit_currmod([t, t, t], waveforms)

    assert isinstance(res[0], np.ndarray)
    assert len(res[0]) == 7
    assert isinstance(res[2], np.ndarray)
    assert isinstance(res[3], np.ndarray)


def test_fit_empty_raises():
    with pytest.raises(ValueError, match="must not be empty"):
        hpge_pars.fit_currmod([], [])


def test_fit_with_current_pulse_model():
    t = np.linspace(-1000, 2000, 3001)
    true_pars = [100.0, 0.0, 60.0, 0.6, 100.0, 0.2, 60.0]
    y = current_pulse_model(t, *true_pars)

    popt, _, x, y_fit, _ = hpge_pars.fit_currmod([t], [y])

    assert len(popt) == 7
    # height and peak location should be recovered to within 20 %
    assert abs(popt[0] - true_pars[0]) / true_pars[0] < 0.2
    assert abs(popt[1] - true_pars[1]) < 20  # within 20 ns
    # model curve shapes must span the fitting window
    assert len(x) > 0
    assert len(y_fit) == len(x)


def test_fit_amplitude_scaling():
    t = np.linspace(-1000, 2000, 3001)
    y = current_pulse_model(t, 100.0, 0.0, 60.0, 0.6, 100.0, 0.2, 60.0)

    popt1, _, _, _, _ = hpge_pars.fit_currmod([t], [y])
    popt2, _, _, _, _ = hpge_pars.fit_currmod([t], [y * 3.0])

    # height should scale by exactly the same factor (3x) within numerical tolerance
    assert abs(popt2[0] / popt1[0] - 3.0) < 0.05


def test_fit_gauss():
    # setup the fit
    fitter = hpge_pars.fit_noise_gauss(
        [1, 2, 3], bins=10, fit_range=(0, 5), sigma_range=(2, 20)
    )

    # check fit ran
    assert isinstance(fitter, Minuit)

    # check limits
    assert fitter.values["mu"] >= 0
    assert fitter.values["mu"] <= 5
    assert fitter.values["sigma"] >= 2
    assert fitter.values["sigma"] <= 20

    fig, ax = hpge_pars.plot_gauss_fit([1, 2, 3], fitter, bins=100)

    assert isinstance(fig, Figure)
    assert isinstance(ax, Axes)


def test_get_index(legend_testdata):
    ref_path = legend_testdata.get_path("lh5/prod-ref-l200/")
    path = ref_path / Path("generated/tier/hit/cal/p03/r001")
    files = [str(p) for p in path.glob("*")]

    # we have to be very generous with the (low stats) test file
    pairs, all_dts, selected_dts = hpge_pars.lookup_currmod_fit_data(
        files,
        "ch1084803/hit",
        ewin_center=100,
        ewin_width=20,
        get_drift_time=False,
    )

    assert isinstance(pairs, list)
    assert len(pairs) >= 1
    for idx, file_idx in pairs:
        assert idx > -1
        assert file_idx > -1

    assert isinstance(all_dts, np.ndarray)
    assert isinstance(selected_dts, np.ndarray)
    assert len(selected_dts) == len(pairs)
    assert len(all_dts) >= len(selected_dts)

    # check the first (best) result
    idx, file_idx = pairs[0]

    # now read back in and check

    energy = lh5.read(
        "ch1084803/hit/cuspEmax_ctc_cal", files[file_idx], idx=[idx]
    ).view_as("np")
    AoE = lh5.read("ch1084803/hit/AoE_Classifier", files[file_idx], idx=[idx]).view_as(
        "np"
    )

    assert (energy > 90) & (energy < 110)
    assert abs(AoE) < 1.5


def test_get_index_max_waveforms(legend_testdata):
    ref_path = legend_testdata.get_path("lh5/prod-ref-l200/")
    path = ref_path / Path("generated/tier/hit/cal/p03/r001")
    files = [str(p) for p in path.glob("*")]

    # Wide window to capture several events in the low-stats test file
    pairs_all, all_dts, _ = hpge_pars.lookup_currmod_fit_data(
        files,
        "ch1084803/hit",
        ewin_center=500,
        ewin_width=500,
        get_drift_time=False,
    )
    # With a smaller cap the result must be truncated
    cap = max(1, len(pairs_all) - 1)
    pairs_capped, all_dts_capped, selected_dts_capped = (
        hpge_pars.lookup_currmod_fit_data(
            files,
            "ch1084803/hit",
            ewin_center=500,
            ewin_width=500,
            max_waveforms=cap,
            get_drift_time=False,
        )
    )

    assert len(pairs_capped) == cap
    # all_dts is independent of max_waveforms
    assert len(all_dts_capped) == len(all_dts)
    assert len(selected_dts_capped) == cap


def test_get_index_sorted_by_proximity(legend_testdata):
    ref_path = legend_testdata.get_path("lh5/prod-ref-l200/")
    path = ref_path / Path("generated/tier/hit/cal/p03/r001")
    files = [str(p) for p in path.glob("*")]

    _, all_dts, selected_dts = hpge_pars.lookup_currmod_fit_data(
        files,
        "ch1084803/hit",
        ewin_center=500,
        ewin_width=1000,
        max_waveforms=2,
        get_drift_time=False,
    )

    med = float(np.median(all_dts))
    distances = np.abs(selected_dts - med)
    # Each distance should be <= the next one
    for i in range(len(distances) - 1):
        assert distances[i] <= distances[i + 1]


@pytest.mark.parametrize("align", [None, "tp_max"])
def test_get_dsp_outputs(legend_testdata, align):
    path = Path(
        legend_testdata.get_path("lh5/prod-ref-l200/generated/tier/raw/cal/p03/r001")
    )
    files = sorted(str(p) for p in path.glob("*.lh5"))
    group = "ch1084803/raw"
    waveforms = ["waveform", "wf_blsub", "curr"]
    scalars = ["wf_max", "bl_std"]
    dsp_config = {
        "processors": {
            "bl_mean, bl_std, bl_slope, bl_intercept": {
                "function": "linear_slope_fit",
                "module": "dspeed.processors",
                "args": [
                    "waveform[0:1000]",
                    "bl_mean",
                    "bl_std",
                    "bl_slope",
                    "bl_intercept",
                ],
                "unit": ["ADC", "ADC", "ADC", "ADC"],
            },
            "wf_blsub": {
                "function": "bl_subtract",
                "module": "dspeed.processors",
                "args": ["waveform", "bl_mean", "wf_blsub"],
                "unit": "ADC",
            },
            "tp_min, tp_max, wf_min, wf_max": {
                "function": "min_max",
                "module": "dspeed.processors",
                "args": ["wf_blsub", "tp_min", "tp_max", "wf_min", "wf_max"],
                "unit": ["ns", "ns", "ADC", "ADC"],
            },
            "curr": {
                "function": "avg_current",
                "module": "dspeed.processors",
                "args": [
                    "wf_blsub",
                    1,
                    "curr(shape=len(wf_blsub)-1, period=wf_blsub.period, offset=wf_blsub.offset)",
                ],
                "unit": "ADC/sample",
            },
        }
    }

    # interleaved files, unsorted rows and a repeated event
    file_indices = [1, 0, 1, 0, 1]
    entries = [4, 7, 0, 2, 4]

    out = hpge_pars.get_dsp_outputs(
        files,
        group,
        entries,
        file_indices,
        dsp_config=dsp_config,
        outputs=waveforms + scalars,
        align=align,
    )

    for i, (f, e) in enumerate(zip(file_indices, entries, strict=True)):
        raw = lh5.read(group, files[f], idx=[e])["waveform"].values.nda[0]
        np.testing.assert_array_equal(out.waveform.values[i], raw)

        # the WaveformBrowser is the reference implementation
        browser = WaveformBrowser(
            files[f],
            group,
            dsp_config=dsp_config,
            lines=waveforms + scalars,
            align=align,
        )
        browser.find_entry(e)
        for name in waveforms:
            line = browser.lines[name][0]
            np.testing.assert_array_equal(out[name].times[i], line.get_xdata())
            np.testing.assert_array_equal(out[name].values[i], line.get_ydata())
        for name in scalars:
            assert out[name][i] == browser.lines[name][0].get_ydata()[0]


def test_get_waveform(legend_testdata):
    times, wf = hpge_pars.get_current_pulse(
        legend_testdata.get_path(
            "lh5/prod-ref-l200/generated/tier/raw/cal/p03/r001/l200-p03-r001-cal-20230318T012144Z-tier_raw.lh5"
        ),
        "ch1084803/raw",
        idx=0,
        dsp_config=None,
        dsp_output="waveform",
        align=None,
    )

    assert isinstance(times, np.ndarray)
    assert isinstance(wf, np.ndarray)
    assert len(times) == len(wf)


def test_get_waveforms(legend_testdata):
    raw_file = legend_testdata.get_path(
        "lh5/prod-ref-l200/generated/tier/raw/cal/p03/r001/l200-p03-r001-cal-20230318T012144Z-tier_raw.lh5"
    )
    pairs = [(raw_file, 0), (raw_file, 1)]
    times_list, current_list = hpge_pars.get_current_pulses(
        pairs,
        "ch1084803/raw",
        dsp_config=None,
        dsp_output="waveform",
        align=None,
    )

    assert len(times_list) == 2
    assert len(current_list) == 2
    for t, A in zip(times_list, current_list, strict=True):
        assert isinstance(t, np.ndarray)
        assert isinstance(A, np.ndarray)
        assert len(t) == len(A)


def test_get_waveforms_empty():
    times_list, current_list = hpge_pars.get_current_pulses(
        [],
        "ch1084803/raw",
        dsp_config=None,
        dsp_output="waveform",
        align=None,
    )
    assert times_list == []
    assert current_list == []


def test_get_waveform_maxima():
    t = np.linspace(-1000, 2000, 3001)

    template = norm.pdf(t, loc=200, scale=50)

    rng = np.random.default_rng()
    noise = rng.uniform(size=(100, 3001), low=0, high=1)

    maxi = hpge_pars.get_waveform_maxima(template, noise)

    assert np.all(maxi > 1)
    assert np.all(maxi < 2)


def test_get_noise_maxima_and_sample(legend_testdata):
    raw_file = legend_testdata.get_path(
        "lh5/prod-ref-l200/generated/tier/raw/phy/p03/r001/l200-p03-r001-phy-20230322T160139Z-tier_raw.lh5"
    )
    hit_file = legend_testdata.get_path(
        "lh5/prod-ref-l200/generated/tier/hit/phy/p03/r001/l200-p03-r001-phy-20230322T160139Z-tier_hit.lh5"
    )

    template = np.zeros(1000)
    template[200] = 1.0  # simple spike template

    sample_wfs, a_max = hpge_pars.get_noise_maxima_and_sample(
        [raw_file],
        [hit_file],
        lh5_group="ch1084803/raw",
        energy_var="cuspEmax_ctc_cal",
        dsp_config=None,
        dsp_output="waveform",
        template=template,
        sample_size=5,
    )

    assert sample_wfs.ndim == 2
    assert sample_wfs.shape[0] <= 5
    assert sample_wfs.shape[1] == 1000
    assert len(a_max) > 0
    assert a_max.ndim == 1


@pytest.mark.parametrize("dsp_output", ["waveform", "wf_blsub"])
def test_iter_noise_waveforms(legend_testdata, dsp_output):
    raw_file = legend_testdata.get_path(
        "lh5/prod-ref-l200/generated/tier/raw/phy/p03/r001/l200-p03-r001-phy-20230322T160139Z-tier_raw.lh5"
    )
    hit_file = legend_testdata.get_path(
        "lh5/prod-ref-l200/generated/tier/hit/phy/p03/r001/l200-p03-r001-phy-20230322T160139Z-tier_hit.lh5"
    )
    dsp_config = {
        "processors": {
            "bl_mean, bl_std, bl_slope, bl_intercept": {
                "function": "linear_slope_fit",
                "module": "dspeed.processors",
                "args": [
                    "waveform[0:1000]",
                    "bl_mean",
                    "bl_std",
                    "bl_slope",
                    "bl_intercept",
                ],
                "unit": ["ADC", "ADC", "ADC", "ADC"],
            },
            "wf_blsub": {
                "function": "bl_subtract",
                "module": "dspeed.processors",
                "args": ["waveform", "bl_mean", "wf_blsub"],
                "unit": "ADC",
            },
        }
    }

    # a small buffer, so that the DSP chain is refilled several times
    wfs = list(
        hpge_pars._iter_noise_waveforms(
            [raw_file],
            [hit_file],
            lh5_group="ch1084803/raw",
            energy_var="cuspEmax_ctc_cal",
            dsp_config=dsp_config,
            dsp_output=dsp_output,
            buffer_len=2,
        )
    )

    energies = lh5.read("ch1084803/hit/cuspEmax_ctc_cal", hit_file).view_as("np")
    entries = np.flatnonzero(energies < 5)
    assert len(entries) > 4

    expected = hpge_pars.get_dsp_outputs(
        [raw_file],
        "ch1084803/raw",
        entries,
        np.zeros_like(entries),
        dsp_config=dsp_config,
        outputs=[dsp_output],
    )[dsp_output].values[:, :1000]
    np.testing.assert_array_equal(np.array(wfs), expected)


def test_get_aoe():
    popt = [100, 10, 60, 0.6, 100, 0.2, 60]

    aoe = hpge_pars.estimate_mean_aoe(popt)
    assert isinstance(aoe, float)


def test_plot():
    fig, ax = hpge_pars.plot_currmod_fit_result(
        [1, 2, 3],
        [0, 10, 20],
        np.linspace(0, 3, 1000),
        np.linspace(0, 3, 1000),
        np.linspace(0, 3, 1000),
    )

    assert isinstance(fig, Figure)
    assert isinstance(ax, Axes)


def test_plot_dt_selection():
    rng = np.random.default_rng(0)
    all_dts = rng.uniform(0, 1000, 200)
    selected_dts = rng.choice(all_dts, 10, replace=False)

    fig, ax = hpge_pars.plot_dt_selection(all_dts, selected_dts)

    assert isinstance(fig, Figure)
    assert isinstance(ax, Axes)
    # The shaded band and the legend entry for selected waveforms must be present
    assert ax.get_legend() is not None


def test_plot_dt_selection_empty():
    fig, ax = hpge_pars.plot_dt_selection(np.array([]), np.array([]))
    assert isinstance(fig, Figure)
    assert isinstance(ax, Axes)
    # no legend when there is nothing to show
    assert ax.get_legend() is None


def test_lookup_eres(config, test_l200data):
    meta = hpge_pars.lookup_energy_res_metadata(
        test_l200data / "v2.1.5",
        config.metadata,
        "l200-p03-r000-phy",
        hit_tier_name="pht",
    )

    assert isinstance(meta, AttrsDict)
    for k, v in meta.items():
        assert isinstance(k, str)
        assert "expression" in v
        assert "parameters" in v

    meta = hpge_pars.lookup_energy_res_metadata(
        test_l200data / "v3.0.0",
        config.metadata,
        "l200-p16-r008-ssc",
        hit_tier_name="hit",
    )

    assert isinstance(meta, AttrsDict)
    for k, v in meta.items():
        assert isinstance(k, str)
        assert "expression" in v
        assert "parameters" in v


def test_eres_func():
    assert hpge_pars.build_energy_res_func("FWHMLinear") is energy_cal.FWHMLinear.func
    assert (
        hpge_pars.build_energy_res_func("FWHMQuadratic")
        is energy_cal.FWHMQuadratic.func
    )
    with pytest.raises(NotImplementedError):
        hpge_pars.build_energy_res_func("FWHMCubic")


def test_build_eres_funcs(config, test_l200data):
    meta = hpge_pars.build_energy_res_func_dict(
        test_l200data / "v2.1.5",
        config.metadata,
        "l200-p03-r000-phy",
        hit_tier_name="pht",
    )

    assert isinstance(meta, dict)
    assert list(meta.keys()) == ["V02160A"]


def test_lookup_aoeres(config, test_l200data):
    meta = hpge_pars.lookup_aoe_res_metadata(
        test_l200data / "v2.1.5",
        config.metadata,
        "l200-p03-r000-phy",
        hit_tier_name="pht",
    )

    assert isinstance(meta, AttrsDict)
    for k, v in meta.items():
        assert isinstance(k, str)
        assert "expression" in v
        assert "parameters" in v

    meta = hpge_pars.lookup_aoe_res_metadata(
        test_l200data / "v3.0.0",
        config.metadata,
        "l200-p16-r008-ssc",
        hit_tier_name="hit",
    )

    assert isinstance(meta, AttrsDict)
    for k, v in meta.items():
        assert isinstance(k, str)
        assert "expression" in v
        assert "parameters" in v


def test_aoeres_func():
    assert hpge_pars.build_aoe_res_func("SigmaFit") is AoE_cal.SigmaFit.func
    with pytest.raises(NotImplementedError):
        hpge_pars.build_aoe_res_func("SigmoidFit")


def test_build_aoe_res_func_from_entry():
    entry = {"expression": "SigmaFit", "parameters": {"a": 0.0001, "b": 0, "c": 1}}
    f = hpge_pars.build_aoe_res_func_from_entry(entry)
    assert isinstance(f, Callable)
    # SigmaFit with b=0: sigma = sqrt(a) = sqrt(0.0001) = 0.01, constant across E
    assert f(2039) == pytest.approx(0.01, abs=1e-6)
    assert f(500) == pytest.approx(0.01, abs=1e-6)


def test_build_aoeres_funcs(config, test_l200data):
    meta = hpge_pars.build_aoe_res_func_dict(
        test_l200data / "v2.1.5",
        config.metadata,
        "l200-p03-r000-phy",
        hit_tier_name="pht",
    )

    assert isinstance(meta, dict)
    assert list(meta.keys()) == ["V02160A"]
    assert meta["V02160A"](2000) == pytest.approx(0.007, abs=0.001)


def test_lookup_psd_cut_vals(config, test_l200data):
    meta = hpge_pars.lookup_psd_cut_values(
        test_l200data / "v2.1.5",
        config.metadata,
        "l200-p03-r000-phy",
        hit_tier_name="pht",
    )

    assert isinstance(meta, AttrsDict)
    for k, v in meta.items():
        assert isinstance(k, str)
        assert "aoe" in v
        assert "low_side" in v.aoe
        assert "high_side" in v.aoe

    meta = hpge_pars.lookup_psd_cut_values(
        test_l200data / "v3.0.0",
        config.metadata,
        "l200-p16-r008-ssc",
        hit_tier_name="hit",
    )

    assert isinstance(meta, AttrsDict)
    for k, v in meta.items():
        assert isinstance(k, str)
        assert "aoe" in v
        assert "low_side" in v.aoe
        assert "high_side" in v.aoe


def test_aoe_lookups_read_default_block(config, test_l200data, tmp_path):
    # newer data productions store the A/E results under results.aoe.default
    par_dir = test_l200data / "v3.0.0" / "generated" / "par" / "hit"
    shutil.copytree(par_dir, tmp_path / "hit")
    for f in (tmp_path / "hit").rglob("*-par_hit.yaml"):
        pars = dbetto.utils.load_dict(f)
        for detpars in pars.values():
            if "aoe" in detpars.get("results", {}):
                detpars["results"]["aoe"] = {"default": detpars["results"]["aoe"]}
        dbetto.utils.write_dict(pars, f)

    args = (test_l200data / "v3.0.0", config.metadata, "l200-p16-r008-ssc")
    new_db = TextDB(tmp_path / "hit", lazy=False)

    for lookup in (hpge_pars.lookup_aoe_res_metadata, hpge_pars.lookup_psd_cut_values):
        expected = lookup(*args, hit_tier_name="hit")
        assert len(expected) > 0
        assert lookup(*args, hit_tier_name="hit", pars_db=new_db) == expected


def test_currmod_data_cal_run(fresh_config):
    runid = "l200-p02-r000-phy"
    assert hpge_pars.currmod_data_cal_run(fresh_config, runid) is None
    fresh_config.paths["l200data"] = Path("l200data")
    assert hpge_pars.currmod_data_cal_run(fresh_config, runid) == "l200-p02-r000-cal"
