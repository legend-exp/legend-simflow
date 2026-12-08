from __future__ import annotations

import logging
from pathlib import Path

import dbetto
import pytest
from dbetto import AttrsDict

import legendsimflow.aggregate as agg_mod
from legendsimflow import aggregate as agg
from legendsimflow import patterns
from legendsimflow.exceptions import SimflowConfigError
from legendsimflow.metadata import get_tier_settings


def test_simid_aggregates(fresh_config):
    config = fresh_config
    assert agg.get_simid_njobs(config, "birds_nest_K40") == 2

    val = agg.gen_list_of_simid_outputs(config, "stp", "birds_nest_K40")
    assert isinstance(val, list)
    assert len(val) == 2

    val = agg.gen_list_of_simid_outputs(config, "vtx", "birds_nest_K40")
    assert isinstance(val, list)
    assert len(val) == 2

    config.benchmark.enabled = True
    config.benchmark.n_primaries.stp = 999

    assert agg.get_simid_njobs(config, "birds_nest_K40") == 1


def test_simid_harvesting(config):
    simids = agg.gen_list_of_all_simids(config)
    assert isinstance(simids, list)
    assert all(isinstance(s, str) for s in simids)
    assert len(simids) == 12


def test_simid_outputs(config):
    outputs = agg.gen_list_of_all_simid_outputs(config, "stp")
    assert isinstance(outputs, list)
    assert all(isinstance(s, Path) for s in outputs)
    assert len(outputs) == sum(
        [agg.get_simid_njobs(config, s) for s in agg.gen_list_of_all_simids(config)]
    )


def test_process_simlist_is_cumulative(config):
    # evt must include vtx/stp/opt/hit outputs for the same simid
    simid = "birds_nest_K40"
    targets_evt = agg.process_simlist(config, simlist=[f"evt.{simid}"])

    targets_stp = agg.process_simlist(config, simlist=[f"stp.{simid}"])
    targets_opt = agg.process_simlist(config, simlist=[f"opt.{simid}"])
    targets_hit = agg.process_simlist(config, simlist=[f"hit.{simid}"])

    assert targets_evt != []
    assert set(targets_stp).issubset(targets_evt)
    assert set(targets_opt).issubset(targets_evt)
    assert set(targets_hit).issubset(targets_evt)

    assert not set(targets_evt).issubset(targets_hit)
    assert not set(targets_evt).issubset(targets_opt)

    # cvt must include evt outputs (and therefore also lower tiers)
    simid2 = "pen_plates_Ra224_to_Pb208"
    targets_cvt = agg.process_simlist(config, simlist=[f"cvt.{simid2}"])
    targets_evt2 = agg.process_simlist(config, simlist=[f"evt.{simid2}"])

    assert targets_cvt != []
    assert set(targets_evt2).issubset(targets_cvt)


def test_process_simlist_adds_l200data_pdfs(fresh_config, monkeypatch):
    merged = patterns.output_merged_l200data_pdf_filename(fresh_config)
    simid = "birds_nest_K40"

    # no data production: nothing to histogram
    assert merged not in agg.process_simlist(fresh_config, simlist=[f"pdf.{simid}"])

    fresh_config.paths.l200data = Path("/some/l200data")
    targets = agg.process_simlist(fresh_config, simlist=[f"pdf.{simid}"])
    assert targets.count(merged) == 1
    assert merged not in agg.process_simlist(fresh_config, simlist=[f"cvt.{simid}"])

    # once, whatever the number of simids reaching the pdf tier
    targets = agg.process_simlist(
        fresh_config, simlist=[f"pdf.{simid}", "pdf.pen_plates_Ra224_to_Pb208"]
    )
    assert targets.count(merged) == 1

    get_tier_settings = agg_mod.get_tier_settings
    monkeypatch.setattr(
        agg_mod,
        "get_tier_settings",
        lambda c, t: get_tier_settings(c, t)
        | ({"build_l200data_pdfs": False} if t == "pdf" else {}),
    )
    assert merged not in agg.process_simlist(fresh_config, simlist=[f"pdf.{simid}"])


def test_process_simlist_is_cumulative_make_steps(config):
    make_steps = ["stp", "evt"]
    simid = "birds_nest_K40"
    targets_evt = agg.process_simlist(
        config, simlist=[f"evt.{simid}"], make_steps=make_steps
    )
    targets_stp = agg.process_simlist(
        config, simlist=[f"stp.{simid}"], make_steps=["stp"]
    )
    targets_opt = agg.process_simlist(
        config, simlist=[f"opt.{simid}"], make_steps=["opt"]
    )
    targets_hit = agg.process_simlist(
        config, simlist=[f"hit.{simid}"], make_steps=["hit"]
    )

    assert targets_evt != []
    assert set(targets_stp).issubset(targets_evt)

    assert not set(targets_opt).issubset(targets_evt)
    assert not set(targets_hit).issubset(targets_evt)


@pytest.mark.parametrize("step", ["vtx", "par"])
def test_process_simlist_rejects_non_simid_steps(config, step):
    with pytest.raises(SimflowConfigError):
        agg.process_simlist(config, simlist=[f"{step}.birds_nest_K40"])


def test_hpge_harvesting(config):
    cry = agg.crystal_meta(
        config, config.metadata.hardware.detectors.germanium.diodes.V99000A
    )
    assert isinstance(cry, AttrsDict)
    assert cry.name == "000"
    assert cry.order == "99"

    assert agg.start_key(config, "l200-p02-r005-phy") == "20220602T000000Z"

    # r000-r002 have an empty skip list, so V99000A is present; r003+ have V99000A skip-listed
    assert agg.gen_list_of_hpges_valid_for_modeling(config, "l200-p02-r001-phy") == [
        "V99000A"
    ]

    hpges = agg.gen_list_of_all_hpges_valid_for_modeling(config)
    assert isinstance(hpges, dict)
    assert sorted(hpges.keys()) == [
        "l200-p02-r000-phy",
        "l200-p02-r001-phy",
        "l200-p02-r002-phy",
        "l200-p02-r003-phy",
        "l200-p02-r004-phy",
        "l200-p02-r005-phy",
        "l200-p02-r006-phy",
        "l200-p02-r007-phy",
    ]
    # maps hpge -> {"is_modelable": flag, "operational_voltage_in_V": voltage,
    # "usability": usability} for every deployed HPGe
    assert hpges["l200-p02-r000-phy"] == {
        "V99000A": {
            "is_modelable": True,
            "operational_voltage_in_V": 4200,
            "usability": "on",
        },
        "B99000A": {
            "is_modelable": False,
            "operational_voltage_in_V": None,
            "usability": "off",
        },
    }


@pytest.mark.parametrize("usability", ["off", "ac"])
def test_hpge_is_modelable_requires_usability_on(config, usability):
    """A detector is excluded when its usability is not "on".

    Even with an otherwise fully valid modeling profile (voltage headroom
    above depletion, impurity curve), OFF/AC detectors must be excluded.
    """
    common_kwargs = {
        "skip": {},
        "operational_voltage": 4200,
        "tune_hpge_impurities_on_data": False,
        "psd_usability": "valid",
        "min_voltage_above_depletion": 100,
    }
    assert agg_mod._hpge_is_modelable(config, "V99000A", "on", **common_kwargs)
    assert not agg_mod._hpge_is_modelable(config, "V99000A", usability, **common_kwargs)


def test_hpge_modeling_voltage_threshold_configurable(fresh_config, monkeypatch):
    config = fresh_config
    runid = "l200-p02-r000-phy"
    monkeypatch.setattr(
        agg,
        "get_tier_settings",
        lambda _cfg, tier: AttrsDict(
            {"tune_hpge_impurities_on_data": False} if tier == "hit" else {}
        ),
    )

    # V99000A: depletion 4000 V, operated at 4200 V -> 200 V headroom.
    # with the default 100 V margin it is modelable
    assert agg.gen_hpge_modeling_status(config, runid)["V99000A"]["is_modelable"]

    # raising the required margin above the 200 V headroom (via the modeling par
    # settings) drops it from the modelable set
    monkeypatch.setattr(
        agg,
        "get_par_settings",
        lambda _cfg, par: AttrsDict(
            {
                "min_voltage_above_depletion_in_V": 300,
                "use_default_impurity_curve": False,
            }
            if par == "modeling"
            else {}
        ),
    )
    assert not agg.gen_hpge_modeling_status(config, runid)["V99000A"]["is_modelable"]


def test_hpge_modeling_with_impurity_model(fresh_config, monkeypatch, tmp_path):
    config = fresh_config
    runid = "l200-p02-r000-phy"
    monkeypatch.setattr(
        agg,
        "get_tier_settings",
        lambda _cfg, tier: AttrsDict(
            {"tune_hpge_impurities_on_data": False} if tier == "hit" else {}
        ),
    )
    # V99000A has only 200 V headroom above depletion, the impurity model
    # replaces the voltage check
    monkeypatch.setattr(
        agg,
        "get_par_settings",
        lambda _cfg, par: AttrsDict(
            {
                "min_voltage_above_depletion_in_V": 300,
                "use_default_impurity_curve": False,
            }
            if par == "modeling"
            else {}
        ),
    )
    impurity_file = tmp_path / "impurity.yaml"
    config.paths.hpge_impurity_model = str(impurity_file)

    dbetto.utils.write_dict(
        {"V99000A": {"slope": 0.1, "depletion_voltage": 3000}}, impurity_file
    )
    assert agg.gen_hpge_modeling_status(config, runid)["V99000A"]["is_modelable"]

    dbetto.utils.write_dict(
        {"V99000B": {"slope": 0.1, "depletion_voltage": 3000}}, impurity_file
    )
    assert not agg.gen_hpge_modeling_status(config, runid)["V99000A"]["is_modelable"]

    # without crystal metadata, only an impurity curve in the model makes the
    # detector modelable
    monkeypatch.setattr(agg, "crystal_meta", lambda *_: None)
    entry = {"slope": 0.1, "depletion_voltage": 3000}
    dbetto.utils.write_dict({"V99000A": entry}, impurity_file)
    assert not agg.gen_hpge_modeling_status(config, runid)["V99000A"]["is_modelable"]

    curve = {
        "model": "linear_boule",
        "parameters": {"a": 5.0, "b": 0.1},
        "detector_offset_in_mm": 80.0,
    }
    dbetto.utils.write_dict(
        {"V99000A": entry | {"impurity_curve": curve}}, impurity_file
    )
    assert agg.gen_hpge_modeling_status(config, runid)["V99000A"]["is_modelable"]


def test_hpge_without_impurity_curve(fresh_config, monkeypatch):
    config = fresh_config
    runid = "l200-p02-r000-phy"
    monkeypatch.setattr(agg, "crystal_meta", lambda *_: None)

    # by default, detectors without a curve are not modeled
    assert not agg.gen_hpge_modeling_status(config, runid)["V99000A"]["is_modelable"]

    modeling = agg.get_par_settings(config, "modeling")
    modeling.use_default_impurity_curve = True
    monkeypatch.setattr(
        agg,
        "get_par_settings",
        lambda _cfg, par: modeling if par == "modeling" else AttrsDict({}),
    )
    assert agg.gen_hpge_modeling_status(config, runid)["V99000A"]["is_modelable"]


@pytest.mark.parametrize(
    ("change", "valid"),
    [
        ({}, True),
        ({"slices": {"A": {"detector_offset_in_mm": 80}}}, True),
        ({"slices": {"A": {"status": "invalid"}}}, False),
        ({"slices": {"B": {"status": "valid"}}}, False),
        ({"impurity_measurements": {"status": "invalid"}}, False),
        ({"impurity_curve": None}, False),
    ],
)
def test_hpge_is_modelable_crystal_curve_validity(config, monkeypatch, change, valid):
    diode = config.metadata.hardware.detectors.germanium.diodes.V99000A
    crystal = dict(agg.crystal_meta(config, diode)) | change
    crystal = AttrsDict({k: v for k, v in crystal.items() if v is not None})
    monkeypatch.setattr(agg, "crystal_meta", lambda *_: crystal)

    kwargs = {
        "usability": "on",
        "skip": {},
        "operational_voltage": 4200,
        "tune_hpge_impurities_on_data": False,
        "psd_usability": "valid",
        "min_voltage_above_depletion": 100,
    }
    assert agg_mod._hpge_is_modelable(config, "V99000A", **kwargs) == valid
    # the default curve replaces any invalid or missing crystal curve
    assert agg_mod._hpge_is_modelable(
        config, "V99000A", use_default_impurity_curve=True, **kwargs
    )


def test_hpge_is_modelable_with_impurity_tuning(config):
    kwargs = {
        "usability": "on",
        "skip": {},
        "tune_hpge_impurities_on_data": True,
        "psd_usability": "valid",
        "min_voltage_above_depletion": None,
    }
    # V99000A depletes at 4000 V: the voltage margin is not required
    assert agg_mod._hpge_is_modelable(
        config, "V99000A", operational_voltage=3000, **kwargs
    )
    assert not agg_mod._hpge_is_modelable(
        config, "V99000A", operational_voltage=None, **kwargs
    )
    for psd in ("present", "missing"):
        assert not agg_mod._hpge_is_modelable(
            config,
            "V99000A",
            operational_voltage=4200,
            **(kwargs | {"psd_usability": psd}),
        )
    assert not agg_mod._hpge_is_modelable(
        config,
        "V99000A",
        operational_voltage=4200,
        **(kwargs | {"skip": {"V99000A": "reason"}}),
    )


def test_runlist_harvesting(config):
    assert agg.gen_list_of_all_runids(config) == {
        f"l200-p02-r00{i}-phy" for i in range(8)
    }


def test_merged_drift_time_scans_follow_simlist(fresh_config):
    config = fresh_config
    assert len(agg.gen_list_of_merged_drift_time_scans(config)) == len(
        agg.gen_list_of_all_simids(config)
    )

    config["simlist"] = ["par.birds_nest_K40", "hit.lar_inside"]
    assert [p.name for p in agg.gen_list_of_merged_drift_time_scans(config)] == [
        "birds_nest_K40-hpge-drift-time-scan.lh5",
        "lar_inside-hpge-drift-time-scan.lh5",
    ]


def test_dtmap_stuff(config):
    runid = "l200-p02-r000-phy"
    simid = "stp.pen_plates_Ra224_to_Pb208"

    dtmaps = agg.gen_list_of_dtmaps(config, runid)
    assert len(dtmaps) == 1
    # check that the dtmap filename contains the voltage
    assert "4200V" in str(dtmaps[0])

    assert len(agg.gen_list_of_merged_dtmaps(config, simid)) == 1
    assert len(agg.gen_list_of_dtmap_plots_outputs(config, simid)) == 1

    # dtmap plots are produced as par-tier plots, so they flow through the
    # generic plots aggregator
    par_plots = agg.gen_list_of_plots_outputs(config, "par", simid)
    for p in agg.gen_list_of_dtmap_plots_outputs(config, simid):
        assert p in par_plots
    assert len(agg.gen_list_of_all_plots_outputs(config, "par")) >= 1

    # the cached path must agree with the metadata-querying one
    cache = agg.build_hpge_modeling_cache(config)
    assert cache[runid] == {"V99000A": {"operational_voltage_in_V": 4200}}
    assert agg.gen_list_of_dtmap_plots_outputs(
        config, simid, cache=cache
    ) == agg.gen_list_of_dtmap_plots_outputs(config, simid)
    assert agg.gen_list_of_plots_outputs(config, "par", simid, cache=cache) == par_plots


def test_hpge_ssd_modeling_info_aggregation(fresh_config, tmp_path):
    config = fresh_config
    # keep the fake sidecars out of the shared dummyprod output tree
    config.paths["dtmaps"] = tmp_path

    # the modeling cache the Snakemake rule would pass in: runid -> det -> {opv}.
    # two runids share the same (detector, voltage), so the sidecar is shared
    cache = {
        "l200-p02-r000-phy": {"V02160A": {"operational_voltage_in_V": 4200}},
        "l200-p02-r001-phy": {"V02160A": {"operational_voltage_in_V": 4200}},
    }

    # one sidecar per (detector, voltage), deduplicated across runids
    info_files = agg.gen_list_of_dtmap_info_files(config, cache)
    assert len(info_files) == 1
    assert "4200V" in str(info_files[0])
    assert info_files[0].suffix == ".yaml"

    # write a fake sidecar and check the pivot into runid -> det -> {scalars}
    sidecar = {
        "impurity_scaling_factor": 0.97,
        "measured_depletion_voltage_in_V": 3600,
        "simulated_depletion_voltage_raw_in_V": 3810,
        "simulated_depletion_voltage_in_V": 3650,
    }
    info_files[0].parent.mkdir(parents=True, exist_ok=True)
    dbetto.utils.write_dict(sidecar, info_files[0])

    collected = agg.collect_hpge_ssd_modeling_info(config, cache)
    assert collected == {
        "l200-p02-r000-phy": {"V02160A": sidecar},
        "l200-p02-r001-phy": {"V02160A": sidecar},
    }


def test_par_plots_cache_is_built_once(fresh_config, monkeypatch):
    """The expensive modelable-HPGe cache is built at most once per aggregation."""
    config = fresh_config
    calls = []
    real_build = agg.build_hpge_modeling_cache

    def counting_build(cfg):
        calls.append(cfg)
        return real_build(cfg)

    monkeypatch.setattr(agg, "build_hpge_modeling_cache", counting_build)

    # once for the whole Simflow, not once per simid
    agg.gen_list_of_all_plots_outputs(config, "par")
    assert len(calls) == 1

    # ...and once for the whole simlist
    calls.clear()
    agg.process_simlist(
        config,
        simlist=["hit.birds_nest_K40", "hit.pen_plates_Ra224_to_Pb208"],
        make_steps=["stp", "par", "hit"],
    )
    assert len(calls) == 1

    calls.clear()
    agg.gen_list_of_all_plots_outputs(config, "par", cache=real_build(config))
    assert calls == []

    # nothing is built when no par plot is produced at all
    hit_settings = config.metadata.simprod.config.tier.hit[config.experiment].settings
    hit_settings.__readonly__ = False
    hit_settings["simulate_psd"] = False
    calls.clear()
    agg.gen_list_of_all_plots_outputs(config, "par")
    agg.process_simlist(
        config, simlist=["hit.birds_nest_K40"], make_steps=["stp", "par", "hit"]
    )
    assert calls == []


def test_par_plots_psd_gate(fresh_config):
    config = fresh_config
    simid = "pen_plates_Ra224_to_Pb208"

    # with PSD enabled (the default) the par tier yields the dtmap plots
    assert len(agg.gen_list_of_plots_outputs(config, "par", simid)) >= 1

    # disabling PSD in the hit tier drops them
    hit_settings = config.metadata.simprod.config.tier.hit[config.experiment].settings
    hit_settings.__readonly__ = False
    hit_settings["simulate_psd"] = False
    assert agg.gen_list_of_plots_outputs(config, "par", simid) == []


def test_hpge_voltage_functions(config):
    status = agg.gen_hpge_modeling_status(config, "l200-p02-r000-phy")

    # read from hardware/configuration/opvs, as an integer for the file names
    voltage = status["V99000A"]["operational_voltage_in_V"]
    assert voltage == 4200
    assert isinstance(voltage, int)


def test_currmod_stuff(config):
    runid = "l200-p02-r000-phy"
    simid = "stp.pen_plates_Ra224_to_Pb208"

    assert len(agg.gen_list_of_currmods(config, runid)) == 1
    assert len(agg.gen_list_of_merged_currmods(config, simid)) == 1
    assert len(agg.gen_list_of_elecmods(config, runid)) == 1
    assert len(agg.gen_list_of_merged_elecmods(config, simid)) == 1
    assert len(agg.gen_list_of_currmod_plots_outputs(config, simid)) == 1

    # one electronics-model scan file per detector, across all runs
    cache = {
        "l200-p02-r000-phy": {"V99000A": {}, "V99000B": {}},
        "l200-p02-r001-phy": {"V99000A": {}},
    }
    assert agg.gen_list_of_elecmod_scans(config, cache) == [
        patterns.output_elecmod_scan_filename(config, hpge_detector=det)
        for det in ["V99000A", "V99000B"]
    ]

    # the current-model fit plots are par-tier plot targets
    par_plots = agg.gen_list_of_plots_outputs(config, "par", simid)
    for p in agg.gen_list_of_currmod_plots_outputs(config, simid):
        assert p in par_plots


def test_psl_stuff(config):
    runid = "l200-p02-r000-phy"
    simid = "stp.pen_plates_Ra224_to_Pb208"

    ideal_psls = agg.gen_list_of_ideal_psls(config, runid)
    assert len(ideal_psls) == 1
    assert "4200V" in str(ideal_psls[0])

    realistic_psls = agg.gen_list_of_realistic_psls(config, runid)
    assert len(realistic_psls) == 1
    assert runid in str(realistic_psls[0])

    realistic_merged_psls = agg.gen_list_of_merged_realistic_psls(config, simid)
    assert len(realistic_merged_psls) == 1
    assert runid in str(realistic_merged_psls[0])


def test_tier_evt_stuff(config):
    files = agg.gen_list_of_all_tier_cvt_outputs(config)
    assert len(files) == 12


def test_usability_harvesting(config):
    usability = agg.gen_list_of_all_usabilities(config)
    assert isinstance(usability, dict)
    for v in usability.values():
        assert isinstance(v, dict)

    assert sorted(usability.keys()) == [
        "l200-p02-r000-phy",
        "l200-p02-r001-phy",
        "l200-p02-r002-phy",
        "l200-p02-r003-phy",
        "l200-p02-r004-phy",
        "l200-p02-r005-phy",
        "l200-p02-r006-phy",
        "l200-p02-r007-phy",
    ]
    assert usability["l200-p02-r000-phy"] == {
        "V99000A": {
            "usability": "on",
            "rawid": 1234568,
            "psd_usability": "valid",
        },
        "B99000A": {
            "usability": "off",
            "rawid": 1234569,
            "psd_usability": "missing",
        },
    }


@pytest.mark.parametrize(
    "rc_runid", ["l200-p03-r000-phy", {"l200-p02-r000-phy": "l200-p03-r000-phy"}]
)
def test_usability_harvesting_includes_rc_runs(config, monkeypatch, rc_runid):
    """The RC source runs are cached too, from a single runid or a mapping."""
    evt_settings = AttrsDict(
        {**get_tier_settings(config, "evt"), "random_coincidence_runid": rc_runid}
    )
    monkeypatch.setattr(agg_mod, "get_tier_settings", lambda *_: evt_settings)

    usability = agg.gen_list_of_all_usabilities(config)

    assert "l200-p02-r000-phy" in usability
    assert "l200-p03-r000-phy" in usability
    assert usability["l200-p03-r000-phy"]
    assert all(
        isinstance(entry["rawid"], int)
        for entry in usability["l200-p03-r000-phy"].values()
    )


def test_psd_usability_unknown_value(config, monkeypatch, caplog):
    """Unknown psd.status.low_aoe values should warn and default to 'valid'."""
    original = agg_mod.encode_psd_usability

    # Make encode_psd_usability raise KeyError for any value except "valid"
    # (simulates an unexpected psd.status.low_aoe in the metadata)
    def patched_encode(val):
        if val != "valid":
            raise KeyError(val)
        return original(val)

    monkeypatch.setattr(agg_mod, "encode_psd_usability", patched_encode)

    with caplog.at_level(logging.WARNING, logger="legendsimflow.aggregate"):
        result = agg_mod.gen_list_of_all_usabilities(config)

    assert "unexpected psd.status.low_aoe" in caplog.text
    # B99000A has psd.status.low_aoe="missing" -> triggers warning -> defaults to "valid"
    assert result["l200-p02-r000-phy"]["B99000A"]["psd_usability"] == "valid"


# skip-list tests
# Fixtures: tests/dummyprod/inputs/simprod/config/pars/legend/geds/skip/
#   validity.yaml:
#     - valid_from 20220102T000000Z -> l200-p02-r000-T%-all-skip.yaml  (empty dict {})
#     - valid_from 20220402T000000Z -> l200-p02-r003-T%-all-skip.yaml  (V99000A, B99000A)


def test_skip_list_removes_detector(config, caplog):
    """A detector listed in the skip file for a run is absent from the output."""
    # r003 start_key 20220402T000000Z matches the r003-T%-all-skip.yaml that lists V99000A
    with caplog.at_level(logging.WARNING, logger="legendsimflow.aggregate"):
        hpges = agg.gen_list_of_hpges_valid_for_modeling(config, "l200-p02-r003-phy")
    assert "V99000A" not in hpges


def test_skip_list_time_validity_boundary(config):
    """A detector in the skip file for r003+ is included for r000-r002 but not r003+."""
    # r000-r002: validity points to the empty skip file
    for runid in ("l200-p02-r000-phy", "l200-p02-r001-phy", "l200-p02-r002-phy"):
        hpges = agg.gen_list_of_hpges_valid_for_modeling(config, runid)
        assert "V99000A" in hpges

    # r003-r007: validity points to the skip file listing V99000A
    for runid in (
        "l200-p02-r003-phy",
        "l200-p02-r004-phy",
        "l200-p02-r005-phy",
        "l200-p02-r006-phy",
        "l200-p02-r007-phy",
    ):
        hpges = agg.gen_list_of_hpges_valid_for_modeling(config, runid)
        assert "V99000A" not in hpges


def test_skip_list_empty_mapping_is_noop(config):
    """An empty skip mapping {} leaves the HPGe list unchanged.

    r000-r002 map to l200-p02-r000-T%-all-skip.yaml which is {}: V99000A
    must still appear in the output.
    """
    hpges = agg.gen_list_of_hpges_valid_for_modeling(config, "l200-p02-r000-phy")
    assert "V99000A" in hpges
    assert isinstance(hpges, list)


def test_skip_list_usability_gate_takes_precedence(config, caplog):
    """A detector excluded by the usability gate is absent even if also skip-listed.

    B99000A has usability='off' in the channelmap (excluded before the skip
    check) and is also listed in the r003-T%-all-skip file. It must remain absent
    and must NOT produce a skip-list WARNING (the usability gate fires first).
    """
    with caplog.at_level(logging.WARNING, logger="legendsimflow.aggregate"):
        hpges = agg.gen_list_of_hpges_valid_for_modeling(config, "l200-p02-r003-phy")

    assert "B99000A" not in hpges
    # The skip-list warning should NOT fire for B99000A since the usability gate
    # prunes it before the skip check runs
    assert not any(
        "B99000A" in r.message for r in caplog.records if r.levelname == "WARNING"
    )


def test_skip_list_all_hpges_reflects_exclusion(config):
    """gen_list_of_all_hpges_valid_for_modeling flags skip-covered runs as not modelable."""
    hpges = agg.gen_list_of_all_hpges_valid_for_modeling(config)
    # V99000A is always present in the (widened) status dict; the skip list
    # flips is_modelable. r000-r002 have an empty skip list; r003-r007 skip it.
    for runid in ("l200-p02-r000-phy", "l200-p02-r001-phy", "l200-p02-r002-phy"):
        assert hpges[runid]["V99000A"]["is_modelable"] is True
    for runid in (
        "l200-p02-r003-phy",
        "l200-p02-r004-phy",
        "l200-p02-r005-phy",
        "l200-p02-r006-phy",
        "l200-p02-r007-phy",
    ):
        assert hpges[runid]["V99000A"]["is_modelable"] is False


def test_pivot_detinfo_omits_flags_no_detector_carries():
    """Flags absent from every entry must not appear in the pivoted mapping.

    ``psd_usability`` is only set for HPGe detectors, so an experiment without any (a LAr-only configuration) produces
    a mapping holding ``usability`` alone.  ``cache_detector_usabilities`` must
    therefore not index those keys unconditionally.
    """
    spms_only = {
        "l200-p13-r003-aph": {
            "S002": {"usability": "on"},
            "S003": {"usability": "off"},
        }
    }

    out = agg.pivot_detinfo(spms_only)

    assert set(out) == {"usability"}
    assert out["usability"]["l200-p13-r003-aph"] == {"S002": "on", "S003": "off"}


def test_pivot_detinfo_keeps_flags_carried_by_some_detectors():
    """A flag set by only part of the detectors still pivots for those."""
    mixed = {
        "l200-p03-r000-phy": {
            "S002": {"usability": "on"},
            "V02160A": {"usability": "on", "psd_usability": "valid"},
        }
    }

    out = agg.pivot_detinfo(mixed)

    assert set(out) == {"usability", "psd_usability"}
    assert out["psd_usability"]["l200-p03-r000-phy"] == {"V02160A": "valid"}


def test_pivot_detinfo_flags_list_every_run():
    nested = {
        "l200-p03-r000-phy": {"V02160A": {"is_modelable": True}},
        "l200-p13-r003-aph": {},
    }

    out = agg.pivot_detinfo(nested, flags=("is_modelable", "operational_voltage_in_V"))

    assert out["is_modelable"] == {
        "l200-p03-r000-phy": {"V02160A": True},
        "l200-p13-r003-aph": {},
    }
    assert out["operational_voltage_in_V"] == {
        "l200-p03-r000-phy": {},
        "l200-p13-r003-aph": {},
    }


def test_hpge_modeling_status_without_hpges(config):
    # the p13 channel map holds only SiPMs
    assert agg.gen_hpge_modeling_status(config, "l200-p13-r003-aph") == {}
    usability = agg.gen_list_of_all_usabilities(config, runids=["l200-p13-r003-aph"])
    dets = usability["l200-p13-r003-aph"]
    assert dets
    assert all(det.startswith("S") for det in dets)


def test_simlist_exclude(fresh_config):
    config = fresh_config
    assert "birds_nest_K40" in agg.gen_list_of_all_simids(config)

    config["simlist_exclude"] = ["birds_nest_K40"]
    assert "birds_nest_K40" not in agg.gen_list_of_all_simids(config)

    config["simlist"] = ["stp.birds_nest_K40", "stp.lar_inside"]
    assert agg.process_simlist(config, make_steps=["stp"]) == agg.process_simlist(
        config, simlist=["stp.lar_inside"], make_steps=["stp"]
    )

    config["simlist_exclude"] = "birds_nest_K40, lar_inside"
    assert agg.gen_list_of_tuning_simids(config) == []


def test_simlist_exclude_prefixed_and_bare(fresh_config):
    config = fresh_config
    steps = ["stp", "opt", "hit"]
    config["simlist"] = ["stp.birds_nest_K40", "hit.lar_inside"]
    both = agg.process_simlist(config, make_steps=steps)

    # a prefixed item removes only that item
    config["simlist_exclude"] = ["hit.lar_inside"]
    assert agg.process_simlist(config, make_steps=steps) == agg.process_simlist(
        config, simlist=["stp.birds_nest_K40"], make_steps=steps
    )
    config["simlist_exclude"] = ["stp.lar_inside"]
    assert agg.process_simlist(config, make_steps=steps) == both

    # simlists are expanded
    config["simlist_exclude"] = ["~simlists:test_list"]
    assert agg.process_simlist(config, make_steps=steps) == []


def test_simlist_bare_simid(fresh_config):
    config = fresh_config
    steps = ["stp", "opt", "hit"]
    config["simlist"] = ["lar_inside"]
    assert agg.process_simlist(config, make_steps=steps) == agg.process_simlist(
        config, simlist=["hit.lar_inside"], make_steps=steps
    )


def test_simlist_prefixed_without_simid_steps(fresh_config):
    config = fresh_config
    config["simlist"] = ["~simlists:test_list"]
    with pytest.raises(SimflowConfigError, match=r"missing from .make_steps."):
        agg.process_simlist(config, make_steps=["vtx", "par"])
    config["simlist"] = ["lar_inside"]
    with pytest.raises(SimflowConfigError, match="cannot infer"):
        agg.process_simlist(config, make_steps=["vtx", "par"])


def test_simlist_string(fresh_config):
    config = fresh_config
    steps = ["stp", "opt", "hit"]
    expected = agg.process_simlist(
        config, simlist=["stp.birds_nest_K40", "hit.lar_inside"], make_steps=steps
    )
    for value in ("stp.birds_nest_K40,hit.lar_inside", "~simlists:test_list"):
        config["simlist"] = value
        assert agg.process_simlist(config, make_steps=steps) == expected

    config["simlist"] = "stp.birds_nest_K40"
    assert agg.process_simlist(config, make_steps=steps) == agg.process_simlist(
        config, simlist=["stp.birds_nest_K40"], make_steps=steps
    )


def test_simlist_named(fresh_config):
    config = fresh_config
    config["simlist"] = ["~simlists:test_list", "stp.lar_inside"]
    assert agg.process_simlist(config, make_steps=["stp", "opt", "hit"]) == (
        agg.process_simlist(
            config,
            simlist=["stp.birds_nest_K40", "hit.lar_inside", "stp.lar_inside"],
            make_steps=["stp", "opt", "hit"],
        )
    )

    config["simlist"] = "~simlists:test_list"
    config["simlist_exclude"] = ["lar_inside"]
    assert agg.gen_list_of_tuning_simids(config) == ["birds_nest_K40"]

    config["simlist"] = ["~simlists:nope"]
    with pytest.raises(SimflowConfigError):
        agg.process_simlist(config)
