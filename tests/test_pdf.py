from __future__ import annotations

import awkward as ak
import hist
import lh5
import numpy as np
import pytest
from lgdo import Scalar, Struct
from reboost.math.functions import piecewise_linear_activeness as reference

from legendsimflow.pdf import (
    build_pdf_grid,
    collected_energy,
    dead_layer_models,
    fccd_layer_energy,
    fill_evt_histograms,
    fill_histograms,
    flatten_surface_steps,
    format_pdf_struct,
    group_detectors,
    merge_pdf_files,
    mul1_hits,
    new_histograms,
    piecewise_linear_activeness,
    read_pdf,
    validate_grid,
    write_pdf_file,
)
from legendsimflow.selections import category_levels


def _pdf(pars):
    # one count at x = a + 10 b, so each grid point is recognisable
    h = hist.new.Reg(40, 0, 40).Double()
    h.fill([pars["a"] + 10 * pars["b"]])
    return h


def test_build_pdf_grid(tmp_path):
    axes = {"a": (0, 2, 1), "b": (0, 1, 0.5)}
    grid = build_pdf_grid(_pdf, axes)

    info = grid["grid_info"]
    assert info["axis_0"]["name"].value == "a"
    assert info["axis_1"]["name"].value == "b"
    assert info["axis_1"]["values"]["step"].value == 0.5

    assert sorted(grid["grid"].keys()) == ["a_0", "a_1", "a_2"]
    assert sorted(grid["grid"]["a_0"].keys()) == ["b_0", "b_1", "b_2"]

    # a = 2, b = 0.5 -> x = 7
    weights = grid["grid"]["a_2"]["b_1"].weights.nda
    assert weights[7] == 1
    assert weights.sum() == 1

    lh5.write(grid, "pdf_grid", tmp_path / "grid.lh5")
    read_back = lh5.read("pdf_grid/grid/a_2/b_1", tmp_path / "grid.lh5")
    assert np.array_equal(read_back.weights.nda, weights)


def test_build_pdf_grid_several_pdfs(tmp_path):
    def pdf(pars):
        return {"hit/all": _pdf(pars), "mul1/all": _pdf({"a": 0, "b": pars["b"]})}

    grids = build_pdf_grid(pdf, {"a": (0, 2, 1), "b": (0, 1, 0.5)})
    assert sorted(grids) == ["hit/all", "mul1/all"]
    assert grids["hit/all"]["grid"]["a_2"]["b_1"].weights.nda[7] == 1
    assert grids["mul1/all"]["grid"]["a_2"]["b_1"].weights.nda[5] == 1

    for path, grid in grids.items():
        lh5.write(grid, f"pdf_grid/{path}", tmp_path / "grid.lh5")
    assert (
        lh5.read("pdf_grid/mul1/all/grid/a_2/b_1", tmp_path / "grid.lh5").weights.nda[5]
        == 1
    )


def test_validate_grid(tmp_path):
    grid = build_pdf_grid(_pdf, {"a": (0, 2, 1), "b": (0, 1, 0.5)})
    lh5.write(grid, "pdf_grid", tmp_path / "grid.lh5")
    validate_grid(lh5.read("pdf_grid", tmp_path / "grid.lh5"))

    grid["grid"]["a_1"].remove_field("b_2")
    with pytest.raises(ValueError, match="a_1/b_2 has no histogram"):
        validate_grid(grid)


def test_validate_grid_uneven_axis():
    with pytest.raises(ValueError, match="does not go"):
        build_pdf_grid(_pdf, {"a": (0, 1, 0.3), "b": (0, 1, 1)})


def test_validate_grid_different_binning():
    def pdf(pars):
        return hist.new.Reg(10 + int(pars["a"]), 0, 40).Double()

    with pytest.raises(ValueError, match="different binning"):
        build_pdf_grid(pdf, {"a": (0, 1, 1)})


def test_group_detectors(caplog):
    detectors = {"V01": 1, "B02": 2, "V03": 3}
    groups = group_detectors({"icpc": "V.*", "bege": "B.*"}, detectors)
    assert {g: ids.tolist() for g, ids in groups.items()} == {
        "icpc": [1, 3],
        "bege": [2],
        "all": [1, 2, 3],
    }
    assert group_detectors(None, detectors)["all"].tolist() == [1, 2, 3]

    with caplog.at_level("WARNING"):
        groups = group_detectors({"all": "V.*", "coax": "C.*"}, detectors)
    assert groups["all"].tolist() == [1, 2, 3]
    assert groups["coax"].tolist() == []
    assert "overridden by the implicit all-detector group" in caplog.text
    assert "'coax' matches no detectors" in caplog.text

    groups = group_detectors({"icpc": "V.*"}, detectors, ["V01", "V09"])
    assert groups["V01"].tolist() == [1]
    assert groups["V09"].tolist() == []

    with pytest.raises(ValueError, match="have the name of a detector"):
        group_detectors({"V01": "V01"}, detectors, ["V01"])


_LEVELS = [{"a": "A", "b": "B"}, {"c": "C", "d": "D"}]


def test_fill_histograms():
    groups = {"all": np.array([1, 2]), "icpc": np.array([1])}
    histograms, mul2_hist = new_histograms(_LEVELS, groups)
    assert sorted(histograms) == [("a", "c"), ("a", "d"), ("b", "c"), ("b", "d")]
    assert mul2_hist.ndim == 2

    # events: (a, c) in 1, (a, d) in 2, (b, c) in 1
    energy = np.array([100.0, 200.0, 300.0])
    detector = np.array([1, 2, 1])
    in_category = {
        "a": np.array([True, True, False]),
        "b": np.array([False, False, True]),
        "c": np.array([True, False, True]),
        "d": np.array([False, True, False]),
    }
    fill_histograms(histograms, energy, detector, in_category, groups)

    assert histograms["a", "c"]["all"][100j] == 1
    assert histograms["a", "c"]["icpc"][100j] == 1
    assert histograms["a", "d"]["all"][200j] == 1
    assert histograms["a", "d"]["icpc"].sum() == 0
    assert histograms["b", "c"]["all"].sum() == 1
    assert histograms["b", "d"]["all"].sum() == 0


def test_fill_histograms_single_detectors():
    rng = np.random.default_rng(42)
    energy = rng.uniform(0, 3000, 1000)
    detector = rng.integers(1, 6, 1000)
    in_category = {c: rng.random(1000) < 0.5 for c in "abcd"}
    # V04 and V05 also by mask, through two-detector groups
    groups = group_detectors(
        {"m4": "V0[4X]", "m5": "V0[5X]"},
        {f"V0{i}": i for i in range(1, 6)} | {"VX": 99},
        ["V04", "V05", "V06"],
    )
    histograms, _ = new_histograms(_LEVELS, groups)
    fill_histograms(histograms, energy, detector, in_category, groups)

    for per_group in histograms.values():
        assert per_group["V04"] == per_group["m4"]
        assert per_group["V05"] == per_group["m5"]
        assert per_group["V04"].sum() > 0
        assert per_group["V06"].sum() == 0


def test_fill_evt_histograms():
    # events: 1000 keV in detector 1 with LAr light, 2000 keV in detector 2,
    # a multiplicity-2 event (300 and 700 keV), a hit below threshold
    evt = ak.Array(
        {
            "geds": {
                "energy": [[1000.0], [2000.0], [700.0, 300.0], [10.0]],
                "rawid": [[1], [2], [1, 2], [1]],
                "quality": {"is_good_channel": [[True], [True], [True, True], [True]]},
            },
            "spms": {"multiplicity": [4, 0, 0, 0], "energy_sum": [10.0, 0, 0, 0]},
        }
    )
    groups = {"all": np.array([1, 2]), "det2": np.array([2])}
    levels = category_levels(True, None, None)
    histograms, mul2_hist = new_histograms(levels, groups)
    fill_evt_histograms(
        histograms,
        mul2_hist,
        evt,
        groups,
        energy_thr_kev=25,
        aoe_model=None,
        lar_veto=(4, 4),
    )

    assert histograms["is_spms_coincident",]["all"][1000j] == 1
    assert histograms["is_spms_coincident",]["all"].sum() == 1
    assert histograms["not_spms_coincident",]["all"][2000j] == 1
    assert histograms["not_spms_coincident",]["det2"][2000j] == 1
    assert histograms["is_spms_coincident",]["det2"].sum() == 0
    assert mul2_hist[300j, 700j] == 1
    assert mul2_hist.sum() == 1


def test_write_pdf_file(tmp_path):
    f = tmp_path / "pdf.lh5"
    write_pdf_file(f, Struct(), nr_sim_events=10)
    assert sorted(lh5.ls(f)) == ["nr_sim_events", "pdf"]
    assert lh5.read("nr_sim_events", f).value == 10

    f = tmp_path / "data.lh5"
    write_pdf_file(f, Struct(), livetime_in_s=3.5)
    assert sorted(lh5.ls(f)) == ["livetime_in_s", "pdf"]
    assert lh5.read("livetime_in_s", f).value == 3.5


def test_format_pdf_struct():
    histograms, mul2_hist = new_histograms(_LEVELS, ["all"])
    struct = format_pdf_struct(histograms, _LEVELS, mul2_hist)

    assert (
        struct["mul1"]["a"]["c"]["all"].attrs["description"] == "multiplicity 1, A, C"
    )
    assert (
        struct["mul1"]["b"]["d"]["all"].attrs["description"] == "multiplicity 1, B, D"
    )
    assert "mul2" in struct
    assert "mul2" not in format_pdf_struct(histograms, _LEVELS)


def test_read_pdf(tmp_path):
    # one event at energy n keV in each category n, in both groups
    levels = [
        {"is_spms_coincident": "", "not_spms_coincident": ""},
        {"is_ss_aoe": "", "is_low_aoe": ""},
    ]
    histograms, mul2_hist = new_histograms(levels, ["all", "icpc"])
    for n, per_group in enumerate(histograms.values()):
        for h in per_group.values():
            h.fill([n])
    pdf_file = tmp_path / "pdf.lh5"
    lh5.write(format_pdf_struct(histograms, levels, mul2_hist), "pdf", pdf_file)

    def _counts(selection, **kwargs):
        return read_pdf(selection, pdf_file, **kwargs).values()[:4].tolist()

    assert _counts("mul1") == [1, 1, 1, 1]
    assert _counts("mul1/not_spms_coincident") == [0, 0, 1, 1]
    assert _counts("mul1/*/is_ss_aoe") == [1, 0, 1, 0]
    assert _counts(["mul1/*/is_ss_aoe", "mul1/is_spms_coincident"]) == [1, 1, 1, 0]
    assert _counts("mul1/not_spms_coincident/is_low_aoe", group="icpc") == [0, 0, 0, 1]

    with pytest.raises(ValueError, match="no histogram"):
        read_pdf("mul1/*/is_high_aoe", pdf_file)


def test_merge_pdf_files(tmp_path):
    files = []
    for n in (1, 2):
        histograms, mul2_hist = new_histograms(_LEVELS, ["all"])
        histograms["a", "c"]["all"].fill([10.0] * n)
        mul2_hist.fill([100.0], [200.0])
        files.append(tmp_path / f"{n}.lh5")
        lh5.write(format_pdf_struct(histograms, _LEVELS, mul2_hist), "pdf", files[-1])
        lh5.write(Scalar(1000.0 * n), "livetime_in_s", files[-1], wo_mode="append")

    merged = tmp_path / "merged.lh5"
    merge_pdf_files(files, merged)

    assert read_pdf("mul1/a/c", merged)[10j] == 3
    assert read_pdf("mul1", merged).sum() == 3
    assert lh5.read_as("pdf/mul2/all", merged, "hist").sum() == 2
    assert (
        lh5.read("pdf/mul1/a/c/all", merged).attrs["description"]
        == "multiplicity 1, A, C"
    )
    assert lh5.read("livetime_in_s", merged).value == 3000
    assert "nr_sim_events" not in lh5.ls(merged)


def test_mul1_hits():
    # event 0: one hit above 25 keV; event 1: two hits; event 2: one hit in an
    # AC detector; event 3: one hit above and one below threshold
    energy = np.array([100.0, 100.0, 200.0, 100.0, 300.0, 10.0])
    hit_evt = np.array([0, 1, 1, 2, 3, 3])
    is_good = np.array([True, True, True, False, True, False])
    assert mul1_hits(energy, hit_evt, is_good, 25).tolist() == [0, 4]


def _geds_surface():
    # the second hit of event 1 (UID 2) has no depositions near the surface
    return ak.Array(
        {
            "energy": [[1000.0], [800.0, 300.0]],
            "rawid": [[1], [1, 2]],
            "surface": {
                "edep": [[[10.0, 20.0]], [[5.0], []]],
                "distance_to_nplus": [[[0.5, 2.0]], [[0.1], []]],
                "energy_bulk": [[970.0], [795.0, 300.0]],
            },
        }
    )


def test_flatten_surface_steps():
    steps = flatten_surface_steps(_geds_surface(), np.array([1, 2]))

    assert steps["energy_bulk"].tolist() == [970.0, 795.0, 300.0]
    assert steps["hit"].tolist() == [0, 0, 1]
    assert steps["det"].tolist() == [0, 0, 0]
    assert steps["edep"].tolist() == [10.0, 20.0, 5.0]


def test_fccd_layer_energy():
    # FCCD 1 mm: the 20 keV at 2 mm are outside the FCCD layer
    steps = flatten_surface_steps(_geds_surface(), np.array([1, 2]))
    energy = fccd_layer_energy(steps, np.array([1.0, 1.0]))
    assert energy.tolist() == [10.0, 5.0, 0.0]


def test_dead_layer_models():
    models = dead_layer_models(
        {"fccd_sigma": (-2, 2, 2), "dlf": (0, 1, 0.5)},
        np.array([1.0, 1.0]),
        # negative and positive uncertainty of each detector
        np.array([[0.1, 0.2], [0.4, 0.8]]),
        (0.5, 2.0),
    )
    assert len(models) == 9
    assert models[(0.0, 0.5)].tolist() == [1.0, 1.0]
    # the FCCD of the second detector is limited to the range
    assert models[(-2.0, 0.0)].tolist() == pytest.approx([0.8, 0.5])
    assert models[(2.0, 1.0)].tolist() == pytest.approx([1.4, 2.0])


def test_dead_layer_models_fixed():
    axes = {"fccd_in_mm": (0.3, 0.9, 0.3), "dlf": (0, 1, 1)}
    models = dead_layer_models(axes, np.array([1.0, 2.0]), np.zeros((2, 2)), (0.5, 3))
    assert len(models) == 6
    # the same FCCD for every detector, not limited to 0.5 mm
    assert models[(0.3, 0.0)].tolist() == pytest.approx([0.3, 0.3])

    with pytest.raises(ValueError, match="exceeds"):
        dead_layer_models(axes, np.array([1.0]), np.zeros((1, 2)), (0.5, 0.6))


@pytest.mark.parametrize("dlf", [0, 0.5, 1])
def test_piecewise_linear_activeness(dlf):
    distance = np.array([0, 0.2, 0.5, 0.9, 1.0, 1.5])
    assert piecewise_linear_activeness(distance, 1.0, dlf) == pytest.approx(
        reference(ak.Array(distance), 1.0, dlf).to_numpy()
    )


def test_collected_energy():
    steps = flatten_surface_steps(_geds_surface(), np.array([1, 2]))

    # activeness at 0.5 mm and 0.1 mm, FCCD 1 mm: 0 and 0 with DLF 0.5, 0.5 and
    # 0.1 with DLF 0
    collected = collected_energy(steps, np.array([1.0, 1.0]), 0.5)
    assert collected.tolist() == pytest.approx([990.0, 795.0, 300.0])
    collected = collected_energy(steps, np.array([1.0, 1.0]), 0)
    assert collected.tolist() == pytest.approx([995.0, 795.5, 300.0])

    # FCCD 0.4 mm: the deposition at 0.5 mm is fully collected
    collected = collected_energy(steps, np.array([0.4, 1.0]), 0.5)
    assert collected.tolist() == pytest.approx([1000.0, 795.0, 300.0])
