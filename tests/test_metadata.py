from __future__ import annotations

import json
import shutil
import tempfile
from pathlib import Path

import pytest
from dbetto import AttrsDict, TextDB

from legendsimflow import metadata
from legendsimflow.exceptions import SimflowConfigError


def test_runinfo_old_metadata_layout(tmp_path):
    (tmp_path / "datasets").mkdir()
    (tmp_path / "dataprod").mkdir()
    (tmp_path / "dataprod" / "runinfo.json").write_text(
        '{"p03": {"r000": {"phy": {"start_key": "20230312T043356Z"}}}}'
    )
    old = AttrsDict(
        {
            "datasets": TextDB(tmp_path / "datasets"),
            "dataprod": TextDB(tmp_path / "dataprod"),
        }
    )
    assert metadata.runinfo(old, "l200-p03-r000-phy").start_key == "20230312T043356Z"


def test_all(config):
    assert isinstance(
        metadata.get_simconfig(config, "stp", "birds_nest_K40"), AttrsDict
    )
    assert (
        metadata.get_simconfig(config, "stp", "birds_nest_K40", "number_of_jobs") == 2
    )
    assert isinstance(
        metadata.smk_hash_simconfig(config, None, tier="stp", simid="birds_nest_K40"),
        str,
    )

    assert "livetime_in_s" in metadata.runinfo(config.metadata, "l200-p02-r000-phy")

    assert (
        metadata.simpars(
            config.metadata, "geds.skip", "l200-p02-r003-phy", config.experiment
        ).V99000A
        == "SSD crashes"
    )

    # default= returns the default when the par directory does not exist
    assert (
        metadata.simpars(
            config.metadata,
            "geds.nonexistent",
            "l200-p02-r002-phy",
            config.experiment,
            default=None,
        )
        is None
    )
    assert (
        metadata.simpars(
            config.metadata,
            "geds.nonexistent",
            "l200-p02-r002-phy",
            config.experiment,
            default=42,
        )
        == 42
    )

    # without default=, a missing par raises
    with pytest.raises((KeyError, LookupError, FileNotFoundError)):
        metadata.simpars(
            config.metadata, "geds.nonexistent", "l200-p02-r002-phy", config.experiment
        )

    assert isinstance(
        metadata.get_vtx_simconfig(config, "lar_hpge_shell_K42"), AttrsDict
    )


def test_simpars_without_validity_file(tmp_path):
    pars = tmp_path / "simprod/config/pars/l200cfg01/geds/elecmod"
    pars.mkdir(parents=True)
    (pars / "settings.yaml").write_text("angle: '000'\n")
    meta = TextDB(tmp_path, lazy=True)

    assert (
        metadata.simpars(
            meta, "geds.elecmod", "l200-p02-r002-phy", "l200cfg01", default=None
        )
        is None
    )
    with pytest.raises(FileNotFoundError):
        metadata.simpars(meta, "geds.elecmod", "l200-p02-r002-phy", "l200cfg01")


def test_run_stuff(config):
    assert metadata.parse_runid("l200-p42-r999-ant") == ("l200", 42, 999, "ant")

    assert metadata.is_runid("l200-p00-r000-phy")
    assert metadata.is_runid("l1000-p00-r000-phy")
    assert not metadata.is_runid("l200-p00-r00-phy")
    assert not metadata.is_runid("l200-p00-r000-ph0")
    assert not metadata.is_runid("l200-k00-r000-phy")
    assert not metadata.is_runid("l200.p00.r000.phy")

    assert metadata.query_runlist_db(config.metadata, "valid.phy.p02") == [
        f"l200-p02-r00{r}-phy" for r in range(8)
    ]
    assert metadata.expand_runlist(config.metadata, "~runlists:valid.phy.p02") == [
        f"l200-p02-r00{r}-phy" for r in range(8)
    ]
    assert metadata.expand_runlist(
        config.metadata, ["~runlists:valid.phy.p02", "~runlists:valid.cal.p02"]
    ) == sorted([f"l200-p02-r00{r}-{dt}" for r in range(8) for dt in ("phy", "cal")])

    # duplicates (explicit runid also matched by a runlist DB query) are removed
    assert metadata.expand_runlist(
        config.metadata, ["~runlists:valid.phy.p02", "l200-p02-r003-phy"]
    ) == [f"l200-p02-r00{r}-phy" for r in range(8)]
    assert metadata.expand_runlist(
        config.metadata, ["l200-p02-r000-phy", "l200-p02-r000-phy"]
    ) == ["l200-p02-r000-phy"]

    assert metadata.get_runlist(config, "exotic_physics_hpge") == config.runlist
    assert metadata.get_runlist(config, "phbr_surface_Ra228_to_Ac228") == [
        "l200-p02-r000-phy",
        "l200-p02-r001-phy",
    ]

    assert metadata.get_runlist(config, "sis1_z8224_src1_Ra224_to_Pb208") == [
        f"l200-p02-r00{r}-phy" for r in range(8)
    ]

    assert (
        metadata.reference_cal_run(config.metadata, "l200-p16-r006-phy")
        == "l200-p16-r006-cal"
    )
    assert (
        metadata.reference_cal_run(config.metadata, "l200-p16-r008-ssc")
        == "l200-p16-r006-cal"
    )
    assert (
        metadata.reference_cal_run(config.metadata, "l200-p16-r009-ssc")
        == "l200-p16-r006-cal"
    )


def test_reference_cal_run_overrides(tmp_path):
    datasets = tmp_path / "datasets"
    shutil.copytree(Path(__file__).parent / "dummyprod/inputs/datasets", datasets)

    # without overrides: same run or closest previous run with calibration data
    (datasets / "run_override.yaml").unlink()
    meta = AttrsDict({"datasets": TextDB(datasets)})
    assert metadata.reference_cal_run(meta, "l200-p02-r003-phy") == "l200-p02-r003-cal"
    assert metadata.reference_cal_run(meta, "l200-p16-r008-ssc") == "l200-p16-r007-cal"

    # p02-r003: whole run (from the start of its calibration) uses p02-r004-cal
    # p02-r005: only the physics run uses p02-r006-cal
    (datasets / "run_override.yaml").write_text(
        """
- valid_from: 20220401T000000Z
  apply:
    - l200-p02-r004-cal-20220501T000000Z
- valid_from: 20220501T000000Z
  mode: reset
  apply: []
- valid_from: 20220602T000000Z
  apply:
    - l200-p02-r006-cal-20220701T000000Z
- valid_from: 20220701T000000Z
  mode: reset
  apply: []
"""
    )
    meta = AttrsDict({"datasets": TextDB(datasets)})

    expected = {
        "l200-p02-r002-phy": "l200-p02-r002-cal",
        "l200-p02-r003-phy": "l200-p02-r004-cal",
        "l200-p02-r003-cal": "l200-p02-r003-cal",
        "l200-p02-r004-phy": "l200-p02-r004-cal",
        "l200-p02-r005-phy": "l200-p02-r006-cal",
        "l200-p02-r005-cal": "l200-p02-r005-cal",
        "l200-p02-r006-phy": "l200-p02-r006-cal",
        # before the first override entry
        "l200-p02-r000-phy": "l200-p02-r000-cal",
    }
    for runid, cal_runid in expected.items():
        assert metadata.reference_cal_run(meta, runid) == cal_runid


def test_is_simid():
    # valid simids
    assert metadata.is_simid("hpge_bulk_Rn222_to_Po214")
    assert metadata.is_simid("birds_nest_K40")
    assert metadata.is_simid("simid123")
    assert metadata.is_simid("with-hyphen")
    assert metadata.is_simid("a")

    # invalid simids
    assert not metadata.is_simid("has.dot")
    assert not metadata.is_simid("has dot")
    assert not metadata.is_simid("has@special")
    assert not metadata.is_simid("")
    assert not metadata.is_simid("tier.simid")


def test_validate_simconfig_keys():
    # all valid keys — should not raise
    valid = {
        "hpge_bulk_Rn222_to_Po214": {},
        "birds_nest_K40": {},
        "simid-with-hyphens": {},
    }
    metadata.validate_simconfig_keys(valid)

    # one invalid key (contains a dot)
    invalid = {"valid_key": {}, "bad.key": {}}
    with pytest.raises(SimflowConfigError, match=r"bad\.key"):
        metadata.validate_simconfig_keys(invalid)

    # multiple invalid keys, block label included in message
    multi_invalid = {"ok": {}, "also.bad": {}, "has space": {}}
    with pytest.raises(SimflowConfigError, match=r"also\.bad"):
        metadata.validate_simconfig_keys(multi_invalid, block="test.block")


def test_get_simconfig_validates_keys(config):
    # getting the full stp simconfig should succeed (all keys are valid simids)
    simcfg = metadata.get_simconfig(config, "stp")
    assert all(metadata.is_simid(k) for k in simcfg)


def test_get_simconfig_invalid_key_raises(config):
    # inject an invalid top-level key and ensure full simconfig load validates it
    simconfig = config.metadata.simprod.config.tier.stp[config.experiment].simconfig
    simconfig.__readonly__ = False
    simconfig[123] = {}

    with pytest.raises(SimflowConfigError, match=r"123"):
        metadata.get_simconfig(config, "stp")


def test_encode_usability():
    assert metadata.encode_usability("on") == 0
    assert metadata.encode_usability("ac") == 1
    assert metadata.encode_usability("off") == 2

    for use in ["on", "off", "ac"]:
        assert metadata.decode_usability(metadata.encode_usability(use)) == use


def test_fccd(config):
    assert metadata.get_sanitized_fccd(config.metadata, "B99000A")[0] == 0.75


def test_fccd_uncertainty(config, caplog):
    assert metadata.get_sanitized_fccd(config.metadata, "B99000A") == (
        0.75,
        0.1,
        0.1,
    )
    with caplog.at_level("WARNING"):
        fccd = metadata.get_sanitized_fccd(config.metadata, "V00000X")
    assert fccd == (1, 0.2, 0.2)
    assert "no usable FCCD uncertainty" in caplog.text


def test_extract_integer():
    """Test extract_integer reads integer from file."""
    with tempfile.TemporaryDirectory() as tmpdir:
        tmpdir_path = Path(tmpdir)
        test_file = tmpdir_path / "test_int.txt"

        # Test simple integer
        test_file.write_text("42")
        assert metadata.extract_integer(test_file) == 42

        # Test with whitespace
        test_file.write_text("  123  \n")
        assert metadata.extract_integer(test_file) == 123

        # Test negative integer
        test_file.write_text("-999")
        assert metadata.extract_integer(test_file) == -999


def test_get_tier_settings_hit(config):
    """get_tier_settings returns the settings object for the hit tier."""
    settings = metadata.get_tier_settings(config, "hit")

    assert "dead_layer_fraction" in settings
    assert "buffer_len" in settings

    assert settings.dead_layer_fraction == 0.5
    assert settings.buffer_len == "500*MB"


def test_deferred_tier_setting(config):
    """deferred_tier_setting defers the lookup to call time."""
    getter = metadata.deferred_tier_setting(config, "hit", "dead_layer_fraction")

    # nothing is looked up before the callable is invoked with the wildcards
    assert callable(getter)
    assert getter(None) == 0.5

    with pytest.raises(KeyError):
        metadata.deferred_tier_setting(config, "hit", "not-a-setting")(None)


def test_get_tier_settings_evt(config):
    """get_tier_settings returns the settings object for the evt tier."""
    settings = metadata.get_tier_settings(config, "evt")

    assert "geds_energy_thr_kev" in settings
    assert "spms_energy_thr_pe" in settings
    assert "buffer_len" in settings

    assert settings.geds_energy_thr_kev == 25
    assert settings.spms_energy_thr_pe == 0
    assert settings.buffer_len == "50*MB"


def test_get_tier_settings_missing(config):
    """get_tier_settings returns an empty block for a tier without settings."""
    assert metadata.get_tier_settings(config, "no-such-tier") == {}


def test_get_par_settings(config):
    """get_par_settings returns the settings object for the par directory."""
    settings = metadata.get_par_settings(config, "ssd")

    assert isinstance(settings, AttrsDict)
    assert settings.grid_size_in_mm == 10.0
    assert settings.ssd_refinement_limits == [0.2, 0.1, 0.05, 0.02]
    assert settings.padding == 3

    settings_empty = metadata.get_par_settings(config, "nonexistent_par")
    assert isinstance(settings_empty, AttrsDict)
    assert len(settings_empty) == 0


def test_get_opt_scintillators(config, monkeypatch):
    # the legend test settings have no scintillators block
    sources = metadata.get_opt_scintillators(config)
    assert sources == {
        "lar": {
            "table": "liquid_argon",
            "material": "lar",
            "model": None,
            "optmap_scaling_factor": 1,
        }
    }

    settings = metadata.get_tier_settings(config, "opt")
    block = {
        "lar": {"table": "liquid_argon", "material": "lar"},
        "pen": {"table": "pen", "material": "pen", "optmap_scaling_factor": 0.5},
    }
    monkeypatch.setattr(
        metadata,
        "get_tier_settings",
        lambda *_: AttrsDict(settings | {"scintillators": block}),
    )
    sources = metadata.get_opt_scintillators(config)
    assert list(sources) == ["lar", "pen"]
    assert sources.lar.optmap_scaling_factor == 1
    assert sources.pen.optmap_scaling_factor == 0.5

    block["lar_patch"] = block.pop("pen")
    with pytest.raises(SimflowConfigError, match="'lar_patch' is not allowed"):
        metadata.get_opt_scintillators(config)
    block["pen"] = block.pop("lar_patch")

    block["pen"]["table"] = "liquid_argon"
    with pytest.raises(SimflowConfigError, match="have the same table"):
        metadata.get_opt_scintillators(config)

    block["pen"].pop("material")
    with pytest.raises(SimflowConfigError, match="has no 'material'"):
        metadata.get_opt_scintillators(config)


def test_get_opt_scintillators_light_model(config, monkeypatch):
    assert metadata.get_opt_scintillators(config).lar.model is None

    settings = metadata.get_tier_settings(config, "opt")
    block = {"pen": {"table": "pen", "material": "pen"}}
    monkeypatch.setattr(
        metadata,
        "get_tier_settings",
        lambda *_: AttrsDict(settings | {"scintillators": block}),
    )

    block["pen"]["model"] = {"function": "mypackage.pen_light"}
    assert metadata.get_opt_scintillators(config).pen.model == {
        "function": "mypackage.pen_light",
        "kwargs": {},
    }

    block["pen"]["model"]["kwargs"] = {"prob": 0.1}
    model = metadata.get_opt_scintillators(config).pen.model
    assert model.kwargs.prob == 0.1

    for bad in ("mypackage.pen_light", {"function": "pen_light"}, {}):
        block["pen"]["model"] = bad
        with pytest.raises(SimflowConfigError, match="import path of a function"):
            metadata.get_opt_scintillators(config)

    block["pen"]["model"] = {"function": "mypackage.pen_light", "kwargs": [1]}
    with pytest.raises(SimflowConfigError, match="kwargs must be a mapping"):
        metadata.get_opt_scintillators(config)


def test_get_opt_scintillators_scaling_factor(config, monkeypatch):
    settings = dict(metadata.get_tier_settings(config, "opt"))
    del settings["optmap_scaling_factor"]
    block = {
        "lar": {
            "table": "liquid_argon",
            "material": "lar",
            "optmap_scaling_factor": 0.3,
        },
        "pen": {"table": "pen", "material": "pen", "optmap_scaling_factor": 0.5},
    }
    monkeypatch.setattr(
        metadata,
        "get_tier_settings",
        lambda *_: AttrsDict(settings | {"scintillators": block}),
    )

    # no top-level factor is needed if every source sets its own
    sources = metadata.get_opt_scintillators(config)
    assert sources.lar.optmap_scaling_factor == 0.3
    assert sources.pen.optmap_scaling_factor == 0.5

    del block["pen"]["optmap_scaling_factor"]
    with pytest.raises(
        SimflowConfigError, match="optmap_scaling_factor for light source pen"
    ):
        metadata.get_opt_scintillators(config)

    # tracked photons do not use the factor
    settings["light_source"] = "tracked_photons"
    assert "optmap_scaling_factor" not in metadata.get_opt_scintillators(config).pen


def test_get_opt_light_sources_per_sipm(config, monkeypatch):
    settings = metadata.get_tier_settings(config, "opt")
    block = {
        "lar": {"table": "liquid_argon", "material": "lar"},
        "pen": {
            "table": "pen",
            "material": "pen",
            "model": {"function": "mypackage.pen_light"},
        },
    }

    monkeypatch.setattr(
        metadata,
        "get_tier_settings",
        lambda *_: AttrsDict(settings | {"scintillators": block}),
    )

    assert set(metadata.get_opt_light_sources(config, False)) == {"lar", "pen"}
    assert set(metadata.get_opt_light_sources(config, True)) == {"lar"}


def test_run_livetimes(config):
    assert metadata.run_livetimes(config.metadata, ["l200-p02-r000-phy"]) == {
        "l200-p02-r000-phy": 10000
    }


def test_hpge_fccds(config):
    fccds = json.loads(metadata.hpge_fccds(config.metadata))
    assert fccds["B99000A"]["value"] == 0.75


def test_hpge_impurity_model(fresh_config, tmp_path):
    assert metadata.hpge_impurity_model(fresh_config) == {}
    path = tmp_path / "impurity.yaml"
    path.write_text("V99000A:\n  alpha: 1.0\n")
    fresh_config.paths["hpge_impurity_model"] = path
    assert metadata.hpge_impurity_model(fresh_config).V99000A.alpha == 1.0


def test_opt_light_source_tables(config):
    assert metadata.opt_light_source_tables(config) == ["liquid_argon"]


def test_evt_random_coincidences(config, monkeypatch):
    settings = metadata.get_tier_settings(config, "evt")
    assert metadata.evt_random_coincidences(config)["mode"] == (
        settings.random_coincidence_mode
    )
    monkeypatch.setattr(
        metadata,
        "get_tier_settings",
        lambda *_: AttrsDict(settings | {"add_random_coincidences": False}),
    )
    assert metadata.evt_random_coincidences(config) is None
