from __future__ import annotations

import shutil
import sys

import awkward as ak
import h5py
import lh5
import numpy as np
import pytest
import reboost
import yaml

from legendsimflow.exceptions import SimflowConfigError
from legendsimflow.scripts.tier import evt, opt


def _assert_vtx_follows_tcm(evt_file, stp_file) -> np.ndarray:
    """Check that every evt row has the vertex of the simulated event of its TCM row.

    The evtid of each row of the stp TCM is read from the stp table of its
    first hit, and the expected vertex is the first vtx row with that evtid.
    Returns the evtid of each row.
    """
    stp_file = str(stp_file)
    tcm = lh5.read_as("tcm", stp_file, library="ak")
    key = ak.to_numpy(ak.firsts(tcm.table_key))
    row = ak.to_numpy(ak.firsts(tcm.row_in_table))
    evtid = np.full(len(tcm), -1)
    for uid, name in reboost.get_remage_detector_uids(stp_file).items():
        sel = key == uid
        if np.any(sel):
            table_evtid = lh5.read_as(f"stp/{name}/evtid", stp_file, library="np")
            evtid[sel] = table_evtid[row[sel]]
    assert np.all(evtid >= 0)

    stp_vtx = lh5.read_as("vtx", stp_file, library="ak")
    vtx_evtid, first = np.unique(stp_vtx.evtid.to_numpy(), return_index=True)
    idx = first[np.searchsorted(vtx_evtid, evtid)]
    assert np.array_equal(vtx_evtid[np.searchsorted(vtx_evtid, evtid)], evtid)

    evt_vtx = lh5.read_as("evt/vtx", str(evt_file), library="ak")
    assert len(evt_vtx) == len(tcm)
    for field in ("xloc", "yloc", "zloc"):
        expected = 1000 * stp_vtx[field].to_numpy()[idx]
        assert np.allclose(evt_vtx[field], expected, atol=1e-3), field
    assert np.allclose(evt_vtx.time, stp_vtx.time.to_numpy()[idx])

    return evtid


@pytest.mark.needs_remage
def test_evt_script_cli(
    tmp_path,
    l200_config_factory,
    monkeypatch,
    legend_stp_path,
    legend_opt_path,
    legend_hit_path,
    legend_simstat_part_path,
    legend_detector_usabilities_path,
):
    config_path = l200_config_factory(
        tmp_path,
        settings_by_tier={
            "opt": {
                "store_expected_pes": True,
                "expected_pes_regions": {
                    "nms": {"function": "legendsimflow.confine.is_in_minishroud"}
                },
            }
        },
    )

    evt_file = tmp_path / "evt.lh5"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "evt",
            "--stp-file",
            str(legend_stp_path),
            "--opt-file",
            str(legend_opt_path),
            "--hit-file",
            str(legend_hit_path),
            "--simstat-part-file",
            str(legend_simstat_part_path),
            "--usability-file",
            str(legend_detector_usabilities_path / "usability.yaml"),
            "--rawid-file",
            str(legend_detector_usabilities_path / "rawid.yaml"),
            "--jobid",
            "0000",
            "--evt-file",
            str(evt_file),
            "--simflow-config",
            str(config_path),
        ],
    )
    evt.main()

    assert evt_file.exists(), "evt output file was not created"

    root_keys = lh5.ls(evt_file)
    assert "evt" in root_keys, f"'evt' group missing from {evt_file}; got {root_keys}"

    evt_groups = lh5.ls(evt_file, "evt/")
    for group in ("evt/trigger", "evt/geds", "evt/spms", "evt/coincident"):
        assert group in evt_groups, f"'{group}' missing from evt/; got {evt_groups}"

    trigger_fields = {
        f.removeprefix("evt/trigger/") for f in lh5.ls(evt_file, "evt/trigger/")
    }
    for field in ("run", "period", "evtid", "timestamp"):
        assert field in trigger_fields, (
            f"'trigger/{field}' missing; got {trigger_fields}"
        )

    geds_fields = {f.removeprefix("evt/geds/") for f in lh5.ls(evt_file, "evt/geds/")}
    for field in (
        "energy",
        "energy_sum",
        "quality",
        "multiplicity",
        "rawid",
        "hit_idx",
        "psd",
    ):
        assert field in geds_fields, f"'geds/{field}' missing; got {geds_fields}"

    assert "evt/geds/quality/is_good_channel" in lh5.ls(evt_file, "evt/geds/quality/")

    psd_fields = {
        f.removeprefix("evt/geds/psd/") for f in lh5.ls(evt_file, "evt/geds/psd/")
    }
    for field in ("is_good", "single_temp"):
        assert field in psd_fields, f"'geds/psd/{field}' missing; got {psd_fields}"

    single_temp_fields = {
        f.removeprefix("evt/geds/psd/single_temp/")
        for f in lh5.ls(evt_file, "evt/geds/psd/single_temp/")
    }
    for field in ("aoe", "has_aoe", "is_single_site"):
        assert field in single_temp_fields, (
            f"'geds/psd/single_temp/{field}' missing; got {single_temp_fields}"
        )

    # surface steps (store_surface_steps in the test hit settings): one entry
    # per stored hit, like geds/energy
    geds_lgdo = lh5.read("evt/geds", evt_file)
    for field, units in (
        ("edep", "keV"),
        ("distance_to_nplus", "mm"),
        ("energy_bulk", "keV"),
    ):
        assert geds_lgdo["surface"][field].attrs["units"] == units
    geds = geds_lgdo.view_as("ak")
    for field in ("edep", "distance_to_nplus", "energy_bulk"):
        assert ak.all(ak.num(geds.surface[field]) == ak.num(geds.energy))
    assert ak.all(
        ak.num(geds.surface.edep, axis=2)
        == ak.num(geds.surface.distance_to_nplus, axis=2)
    )
    assert ak.all(ak.flatten(geds.surface.distance_to_nplus, axis=None) < 3)
    # the hits below the 25 keV threshold are dropped, also with the surface steps
    assert ak.all(ak.flatten(geds.energy) > 25)
    assert ak.all(geds.multiplicity == ak.num(geds.energy))

    spms_fields = {f.removeprefix("evt/spms/") for f in lh5.ls(evt_file, "evt/spms/")}
    for field in (
        "energy",
        "energy_sum",
        "is_saturated",
        "rawid",
        "hit_idx",
        "time",
        "multiplicity",
        "expected_pes",
    ):
        assert field in spms_fields, f"'spms/{field}' missing; got {spms_fields}"

    # one expectation per non-OFF channel, in the rawid order
    spms_exp = lh5.read_as("evt/spms/expected_pes", str(evt_file), library="ak")
    spms_rawid = lh5.read_as("evt/spms/rawid", str(evt_file), library="ak")
    assert ak.all(ak.num(spms_exp) == ak.num(spms_rawid))
    assert ak.all(spms_exp >= 0)
    spms_nms = lh5.read_as("evt/spms/expected_pes_nms", str(evt_file), library="ak")
    assert ak.all(ak.num(spms_nms) == ak.num(spms_rawid))
    assert ak.all((spms_nms >= 0) & (spms_nms <= spms_exp * (1 + 1e-5)))

    coincident_fields = {
        f.removeprefix("evt/coincident/") for f in lh5.ls(evt_file, "evt/coincident/")
    }
    for field in ("geds", "spms"):
        assert field in coincident_fields, (
            f"'coincident/{field}' missing; got {coincident_fields}"
        )

    # RC is disabled → rc_energy and rc_time must not be present
    assert "rc_energy" not in spms_fields, (
        "spms/rc_energy present but --add-random-coincidences was not passed"
    )
    assert "rc_time" not in spms_fields, (
        "spms/rc_time present but --add-random-coincidences was not passed"
    )

    def _read(path: str) -> np.ndarray:
        return lh5.read_as(path, str(evt_file), library="np")

    # geds/energy_sum: float32, all finite and non-negative
    geds_esum = _read("evt/geds/energy_sum")
    assert geds_esum.dtype == np.float32, (
        f"geds/energy_sum dtype should be float32, got {geds_esum.dtype}"
    )
    assert np.all(np.isfinite(geds_esum)), "geds/energy_sum contains non-finite values"
    assert np.all(geds_esum >= 0), "geds/energy_sum contains negative values"

    # spms/energy_sum: float32, all finite and non-negative
    spms_esum = _read("evt/spms/energy_sum")
    assert spms_esum.dtype == np.float32, (
        f"spms/energy_sum dtype should be float32, got {spms_esum.dtype}"
    )
    assert np.all(np.isfinite(spms_esum)), "spms/energy_sum contains non-finite values"
    assert np.all(spms_esum >= 0), "spms/energy_sum contains negative values"

    # geds/multiplicity: non-negative integers
    geds_mult = _read("evt/geds/multiplicity")
    assert np.all(geds_mult >= 0), "geds/multiplicity contains negative values"

    # spms/multiplicity: non-negative integers
    spms_mult = _read("evt/spms/multiplicity")
    assert np.all(spms_mult >= 0), "spms/multiplicity contains negative values"

    # float64: time since the primary decay, can be hours
    timestamp = _read("evt/trigger/timestamp")
    assert timestamp.dtype == np.float64, (
        f"trigger/timestamp dtype should be float64, got {timestamp.dtype}"
    )

    # spms/time is relative to the trigger timestamp
    spms_time = lh5.read("evt/spms/time", evt_file).flattened_data.flattened_data.nda
    assert len(spms_time) > 0, "no photoelectrons in the evt file"
    assert np.all(np.abs(spms_time) < 1e5), (
        f"spms/time is not relative to the trigger: max {np.max(np.abs(spms_time))} ns"
    )

    # trigger/period: all p03 → code 3
    period_vals = _read("evt/trigger/period")
    assert np.all(period_vals == 3), (
        f"expected period=3 (p03), got unique={np.unique(period_vals)}"
    )

    # trigger/run: values in {0, 1} for r000 and r001
    run_vals = _read("evt/trigger/run")
    assert np.all(np.isin(run_vals, [0, 1])), (
        f"unexpected run values: {np.unique(run_vals)}"
    )

    # primary vertex and particles, both stored by the test stp file. the two
    # runs of the partition file make the TCM rows of the second run start at
    # an offset
    vtx = lh5.read("evt/vtx", evt_file)
    assert set(vtx.keys()) == {"xloc", "yloc", "zloc", "time", "energy"}
    assert vtx["xloc"].attrs["units"] == "mm"
    assert vtx["energy"].attrs["units"] == "keV"
    # one 2 MeV gamma per event
    energy = vtx["energy"].view_as("ak")
    assert ak.all(ak.num(energy) == 1)
    assert np.allclose(ak.flatten(energy), 2000)
    assert len(yaml.safe_load(legend_simstat_part_path.read_text())["job_0000"]) == 2
    _assert_vtx_follows_tcm(evt_file, legend_stp_path)


@pytest.mark.needs_remage
def test_evt_script_cli_skip_opt(
    tmp_path,
    l200_config_factory,
    monkeypatch,
    legend_stp_path,
    legend_hit_path,
    legend_simstat_part_path,
    legend_detector_usabilities_path,
):
    """--skip-opt: no opt file passed; geds table present, spms table absent."""
    config_path = l200_config_factory(tmp_path)

    evt_file = tmp_path / "evt.lh5"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "evt",
            "--stp-file",
            str(legend_stp_path),
            "--hit-file",
            str(legend_hit_path),
            "--simstat-part-file",
            str(legend_simstat_part_path),
            "--usability-file",
            str(legend_detector_usabilities_path / "usability.yaml"),
            "--rawid-file",
            str(legend_detector_usabilities_path / "rawid.yaml"),
            "--jobid",
            "0000",
            "--evt-file",
            str(evt_file),
            "--simflow-config",
            str(config_path),
            "--skip-opt",
        ],
    )
    evt.main()

    _assert_vtx_follows_tcm(evt_file, legend_stp_path)

    assert evt_file.exists(), "evt output file was not created"

    evt_groups = lh5.ls(evt_file, "evt/")

    # these groups must be present
    for group in ("evt/trigger", "evt/geds", "evt/coincident"):
        assert group in evt_groups, f"'{group}' missing from evt/; got {evt_groups}"

    # spms table must be absent (opt tier was skipped)
    assert "evt/spms" not in evt_groups, (
        f"'evt/spms' should be absent when --skip-opt is set, got {evt_groups}"
    )

    coincident_fields = {
        f.removeprefix("evt/coincident/") for f in lh5.ls(evt_file, "evt/coincident/")
    }

    # geds coincidence flag must be present
    assert "geds" in coincident_fields, (
        f"'coincident/geds' missing; got {coincident_fields}"
    )
    # spms coincidence flag must be absent (no opt data)
    assert "spms" not in coincident_fields, (
        f"'coincident/spms' should be absent when --skip-opt is set; got {coincident_fields}"
    )


@pytest.mark.needs_remage
def test_evt_script_cli_without_vertices(
    tmp_path,
    l200_config_factory,
    monkeypatch,
    legend_stp_path,
    legend_hit_path,
    legend_simstat_part_path,
    legend_detector_usabilities_path,
):
    """Without vertex information in the stp file, evt/vtx is not written."""
    # remage writes neither table with /RMG/Output/Vertex/SkipPrimaryVertexOutput
    stp_file = tmp_path / "stp.lh5"
    shutil.copy(legend_stp_path, stp_file)
    with h5py.File(stp_file, "a") as f:
        del f["vtx"]
        del f["particles"]

    evt_file = tmp_path / "evt.lh5"
    monkeypatch.setattr(sys, "argv", [
        "evt",
        "--stp-file", str(stp_file),
        "--hit-file", str(legend_hit_path),
        "--simstat-part-file", str(legend_simstat_part_path),
        "--usability-file", str(legend_detector_usabilities_path / "usability.yaml"),
        "--rawid-file", str(legend_detector_usabilities_path / "rawid.yaml"),
        "--jobid", "0000",
        "--evt-file", str(evt_file),
        "--simflow-config", str(l200_config_factory(tmp_path)),
        "--skip-opt",
    ])  # fmt: skip
    evt.main()

    evt_groups = lh5.ls(evt_file, "evt/")
    assert "evt/geds" in evt_groups
    assert "evt/vtx" not in evt_groups


@pytest.mark.needs_remage
def test_evt_script_cli_store_vtx_off(
    tmp_path,
    l200_config_factory,
    monkeypatch,
    legend_stp_path,
    legend_hit_path,
    legend_simstat_part_path,
    legend_detector_usabilities_path,
):
    """With store_vtx off, evt/vtx is not written."""
    evt_file = tmp_path / "evt.lh5"
    config_path = l200_config_factory(tmp_path, {"evt": {"store_vtx": False}})
    monkeypatch.setattr(sys, "argv", [
        "evt",
        "--stp-file", str(legend_stp_path),
        "--hit-file", str(legend_hit_path),
        "--simstat-part-file", str(legend_simstat_part_path),
        "--usability-file", str(legend_detector_usabilities_path / "usability.yaml"),
        "--rawid-file", str(legend_detector_usabilities_path / "rawid.yaml"),
        "--jobid", "0000",
        "--evt-file", str(evt_file),
        "--simflow-config", str(config_path),
        "--skip-opt",
    ])  # fmt: skip
    evt.main()

    evt_groups = lh5.ls(evt_file, "evt/")
    assert "evt/geds" in evt_groups
    assert "evt/vtx" not in evt_groups


@pytest.mark.needs_remage
def test_evt_script_cli_skip_hit(
    tmp_path,
    l200_config_factory,
    monkeypatch,
    legend_stp_path,
    legend_opt_path,
    legend_simstat_part_path,
    legend_detector_usabilities_path,
):
    """--skip-hit: no hit file passed; spms table present, geds table absent.

    The trigger fields must be sourced from the opt tier, so trigger/period
    should still be 3 (p03 runs).
    """
    config_path = l200_config_factory(tmp_path)

    evt_file = tmp_path / "evt.lh5"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "evt",
            "--stp-file",
            str(legend_stp_path),
            "--opt-file",
            str(legend_opt_path),
            "--simstat-part-file",
            str(legend_simstat_part_path),
            "--usability-file",
            str(legend_detector_usabilities_path / "usability.yaml"),
            "--rawid-file",
            str(legend_detector_usabilities_path / "rawid.yaml"),
            "--jobid",
            "0000",
            "--evt-file",
            str(evt_file),
            "--simflow-config",
            str(config_path),
            "--skip-hit",
        ],
    )
    evt.main()

    # the evtid of an event without SiPM light is not known from the opt file
    _assert_vtx_follows_tcm(evt_file, legend_stp_path)

    assert evt_file.exists(), "evt output file was not created"

    evt_groups = lh5.ls(evt_file, "evt/")

    # these groups must be present
    for group in ("evt/trigger", "evt/spms", "evt/coincident"):
        assert group in evt_groups, f"'{group}' missing from evt/; got {evt_groups}"

    # geds table must be absent (hit tier was skipped)
    assert "evt/geds" not in evt_groups, (
        f"'evt/geds' should be absent when --skip-hit is set, got {evt_groups}"
    )

    coincident_fields = {
        f.removeprefix("evt/coincident/") for f in lh5.ls(evt_file, "evt/coincident/")
    }

    # spms coincidence flag must be present
    assert "spms" in coincident_fields, (
        f"'coincident/spms' missing; got {coincident_fields}"
    )
    # geds coincidence flag must be absent (no hit data)
    assert "geds" not in coincident_fields, (
        f"'coincident/geds' should be absent when --skip-hit is set; got {coincident_fields}"
    )

    # with --skip-hit the trigger is sourced from the opt tier; the opt fixture
    # uses l200-p03 runs so period must always be 3
    period_vals = lh5.read_as("evt/trigger/period", str(evt_file), library="np")
    assert np.all(period_vals == 3), (
        f"expected period=3 (p03, from opt tier), got unique={np.unique(period_vals)}"
    )


@pytest.mark.needs_remage
def test_evt_script_cli_skip_hit_tracked_photons(
    tmp_path,
    l200_config_factory,
    monkeypatch,
    legend_tracked_photons_stp_path,
    legend_gdml_path,
    legend_detector_usabilities_path,
):
    stp_file = legend_tracked_photons_stp_path
    config_path = l200_config_factory(
        tmp_path, {"opt": {"light_source": "tracked_photons"}}
    )
    part_file = tmp_path / "partitions.yaml"
    n_tcm = lh5.read_n_rows("tcm", stp_file)
    part_file.write_text(
        yaml.safe_dump({"job_0000": {"l200-p03-r000-phy": [0, n_tcm - 1]}})
    )
    common_args = [
        "--stp-file", str(stp_file),
        "--simstat-part-file", str(part_file),
        "--usability-file", str(legend_detector_usabilities_path / "usability.yaml"),
        "--jobid", "0000",
        "--simflow-config", str(config_path),
    ]  # fmt: skip

    opt_file = tmp_path / "opt.lh5"
    monkeypatch.setattr(sys, "argv", [
        "opt",
        *common_args,
        "--geom-file", str(legend_gdml_path),
        "--opt-file", str(opt_file),
    ])  # fmt: skip
    opt.main()

    evt_file = tmp_path / "evt.lh5"
    monkeypatch.setattr(sys, "argv", [
        "evt",
        *common_args,
        "--opt-file", str(opt_file),
        "--rawid-file", str(legend_detector_usabilities_path / "rawid.yaml"),
        "--evt-file", str(evt_file),
        "--skip-hit",
    ])  # fmt: skip
    evt.main()

    # the last photon row is a later time window of the event before it, so
    # two TCM rows share the vertex of one simulated event
    evtid = _assert_vtx_follows_tcm(evt_file, stp_file)
    last_photon_evtid = lh5.read_as("stp/S002/evtid", stp_file, library="np")[-1]
    assert np.sum(evtid == last_photon_evtid) >= 2

    # the trigger is the first SiPM hit, so the first photon is at 0 ns. a
    # photon below the amplitude threshold leaves the next one, 1 us later
    timestamp = lh5.read_as("evt/trigger/timestamp", evt_file, library="np")
    time = lh5.read_as("evt/spms/time", evt_file, library="ak")
    first = ak.to_numpy(
        ak.fill_none(ak.min(ak.flatten(time, axis=-1), axis=-1), np.nan)
    )
    seen = np.isfinite(first)
    assert seen.sum() > 1
    assert np.allclose(first[seen], np.round(first[seen] / 1000) * 1000, atol=1e-3)
    assert np.mean(first[seen] < 1e-3) > 0.9

    photons = lh5.read_as("stp/S002", stp_file, library="ak")
    assert np.all(np.isin(timestamp[seen], ak.to_numpy(photons.t0)))


@pytest.mark.needs_remage
@pytest.mark.parametrize(
    ("opt_settings", "error"),
    [
        ({"scintillator_volume_name": "not_a_volume"}, "not_a_volume"),
        # no energy is deposited in PEN, so the stp file has no pen table
        (
            {
                "scintillators": {
                    "lar": {"table": "liquid_argon", "material": "lar"},
                    "pen": {"table": "pen", "material": "pen"},
                }
            },
            None,
        ),
        # with optmap_per_sipm the source with a light model is not simulated
        # by the opt tier, so its table must not be merged in the TCM
        (
            {
                "optmap_per_sipm": True,
                "scintillators": {
                    "lar": {
                        "table": "liquid_argon",
                        "material": "lar",
                        "model": {"function": "legendsimflow.opt_models.uniform"},
                    },
                    "pen": {"table": "pen", "material": "pen"},
                },
            },
            "none of the scintillator tables",
        ),
    ],
)
def test_evt_script_cli_scintillator_tables(
    opt_settings,
    error,
    tmp_path,
    l200_config_factory,
    monkeypatch,
    legend_stp_path,
    legend_opt_path,
    legend_hit_path,
    legend_simstat_part_path,
    legend_detector_usabilities_path,
):
    """The scintillator tables come from the opt-tier settings, not from a constant."""
    config_path = l200_config_factory(tmp_path, {"opt": opt_settings})

    monkeypatch.setattr(
        sys,
        "argv",
        [
            "evt",
            "--stp-file",
            str(legend_stp_path),
            "--opt-file",
            str(legend_opt_path),
            "--hit-file",
            str(legend_hit_path),
            "--simstat-part-file",
            str(legend_simstat_part_path),
            "--usability-file",
            str(legend_detector_usabilities_path / "usability.yaml"),
            "--rawid-file",
            str(legend_detector_usabilities_path / "rawid.yaml"),
            "--jobid",
            "0000",
            "--evt-file",
            str(tmp_path / "evt.lh5"),
            "--simflow-config",
            str(config_path),
        ],
    )
    if error is None:
        evt.main()
        assert lh5.read_n_rows("tcm", tmp_path / "evt.lh5") == lh5.read_n_rows(
            "tcm", legend_stp_path
        )
    else:
        with pytest.raises(SimflowConfigError, match=error):
            evt.main()


@pytest.mark.needs_remage
@pytest.mark.parametrize(
    ("thresholds", "expect_veto"),
    [
        ((1_000_000, 1e9), False),  # unreachable: no event fails the veto
        ((0, 0), True),  # multiplicity is never negative: every event fails
    ],
)
def test_evt_script_cli_lar_veto_thresholds(
    thresholds,
    expect_veto,
    tmp_path,
    l200_config_factory,
    monkeypatch,
    legend_stp_path,
    legend_opt_path,
    legend_hit_path,
    legend_simstat_part_path,
    legend_detector_usabilities_path,
):
    """The LAr veto thresholds come from the evt-tier settings, not from constants."""
    mult_thr, esum_thr = thresholds
    config_path = l200_config_factory(
        tmp_path,
        {
            "evt": {
                "lar_veto_multiplicity_thr": mult_thr,
                "lar_veto_energy_sum_pe_thr": esum_thr,
            }
        },
    )

    evt_file = tmp_path / "evt.lh5"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "evt",
            "--stp-file",
            str(legend_stp_path),
            "--opt-file",
            str(legend_opt_path),
            "--hit-file",
            str(legend_hit_path),
            "--simstat-part-file",
            str(legend_simstat_part_path),
            "--usability-file",
            str(legend_detector_usabilities_path / "usability.yaml"),
            "--rawid-file",
            str(legend_detector_usabilities_path / "rawid.yaml"),
            "--jobid",
            "0000",
            "--evt-file",
            str(evt_file),
            "--simflow-config",
            str(config_path),
        ],
    )
    evt.main()

    veto = lh5.read_as("evt/coincident/spms", str(evt_file), library="np")
    assert len(veto) > 0, "the evt fixture produced no events"
    assert np.all(veto == expect_veto), (
        f"with thresholds {thresholds} every coincident/spms must be {expect_veto}, "
        f"got unique={np.unique(veto)}"
    )


def test_evt_script_cli_skip_both_raises(monkeypatch):
    """Passing both --skip-opt and --skip-hit must cause an immediate SystemExit."""
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "evt",
            "--stp-file",
            "dummy_stp.lh5",
            "--simstat-part-file",
            "dummy_simstat.yaml",
            "--usability-file",
            "dummy_usability.yaml",
            "--rawid-file",
            "dummy_rawid.yaml",
            "--jobid",
            "0000",
            "--evt-file",
            "dummy_evt.lh5",
            "--simflow-config",
            "dummy_config.yaml",
            "--skip-opt",
            "--skip-hit",
        ],
    )
    with pytest.raises(SystemExit):
        evt.main()


@pytest.mark.needs_remage
def test_evt_script_cli_store_energy_threshold(
    tmp_path,
    l200_config_factory,
    monkeypatch,
    legend_stp_path,
    legend_opt_path,
    legend_hit_path,
    legend_simstat_part_path,
    legend_detector_usabilities_path,
):
    config_path = l200_config_factory(
        tmp_path, {"evt": {"geds_store_energy_thr_kev": float("-inf")}}
    )

    evt_file = tmp_path / "evt.lh5"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "evt",
            "--stp-file",
            str(legend_stp_path),
            "--opt-file",
            str(legend_opt_path),
            "--hit-file",
            str(legend_hit_path),
            "--simstat-part-file",
            str(legend_simstat_part_path),
            "--usability-file",
            str(legend_detector_usabilities_path / "usability.yaml"),
            "--rawid-file",
            str(legend_detector_usabilities_path / "rawid.yaml"),
            "--jobid",
            "0000",
            "--evt-file",
            str(evt_file),
            "--simflow-config",
            str(config_path),
        ],
    )
    evt.main()

    geds = lh5.read("evt/geds", evt_file).view_as("ak")
    above_thr = geds.energy > 25
    assert ak.any(~above_thr), "no hit below the 25 keV threshold was stored"
    assert ak.all(ak.num(geds.surface.edep) == ak.num(geds.energy))

    # the per-event fields count only the hits above the analysis threshold
    assert ak.all(geds.multiplicity == ak.sum(above_thr, axis=-1))
    esum = ak.sum(geds.energy[above_thr & geds.quality.is_good_channel], axis=-1)
    assert np.allclose(geds.energy_sum, esum, rtol=1e-5)


def test_evt_script_cli_store_energy_threshold_above_raises(
    tmp_path, l200_config_factory, monkeypatch
):
    config_path = l200_config_factory(
        tmp_path, {"evt": {"geds_store_energy_thr_kev": 30}}
    )
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "evt",
            "--stp-file",
            "dummy_stp.lh5",
            "--opt-file",
            "dummy_opt.lh5",
            "--hit-file",
            "dummy_hit.lh5",
            "--simstat-part-file",
            "dummy_simstat.yaml",
            "--usability-file",
            "dummy_usability.yaml",
            "--rawid-file",
            "dummy_rawid.yaml",
            "--jobid",
            "0000",
            "--evt-file",
            str(tmp_path / "evt.lh5"),
            "--simflow-config",
            str(config_path),
        ],
    )
    with pytest.raises(ValueError, match="geds_store_energy_thr_kev"):
        evt.main()
