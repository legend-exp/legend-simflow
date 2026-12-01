# Copyright (C) 2023 Luigi Pertoldi <gipert@pm.me>
#
# This program is free software: you can redistribute it and/or modify it under
# the terms of the GNU Lesser General Public License as published by the Free
# Software Foundation, either version 3 of the License, or (at your option) any
# later version.
#
# This program is distributed in the hope that it will be useful, but WITHOUT
# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
# FOR A PARTICULAR PURPOSE.  See the GNU Lesser General Public License for more
# details.
#
# You should have received a copy of the GNU Lesser General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

from __future__ import annotations

import fnmatch
import logging
from collections.abc import Iterable, Mapping, Sequence
from pathlib import Path

import dbetto
from dbetto import AttrsDict

from . import SimflowConfig, patterns
from .exceptions import SimflowConfigError
from .metadata import (
    encode_psd_usability,
    expand_simlist,
    get_par_settings,
    get_runlist,
    get_simconfig,
    get_tier_settings,
    runinfo,
    simpars,
    simulates_hpge_psd,
)

log = logging.getLogger(__name__)

STEPS_ORDERED: list[str] = ["vtx", "stp", "par", "opt", "hit", "evt", "cvt", "pdf"]


def get_simid_njobs(config: SimflowConfig, simid: str) -> int:
    """Number of jobs that will be generated for a `tier.simid`.

    Based on the information contained in the `stp` tiers simulation
    configuration. If ``config.benchmark`` is true, this function always
    returns 1.
    """
    if config.benchmark.enabled:
        return 1

    sconfig = get_simconfig(config, "stp", simid=simid)

    if "number_of_jobs" in sconfig:
        return sconfig.number_of_jobs
    return get_simconfig(config, "stp", simid=simid, field="number_of_jobs")


def gen_list_of_simid_outputs(
    config: SimflowConfig, tier: str, simid: str, max_files: int | None = None
) -> list[Path]:
    """Generate the list of output files for a `tier.simid`."""
    n_jobs = get_simid_njobs(config, simid)
    if max_files is not None:
        n_jobs = min(n_jobs, max_files)
    return patterns.output_simid_filenames(config, n_jobs, tier=tier, simid=simid)


def gen_list_of_plots_outputs(
    config: SimflowConfig,
    tier: str,
    simid: str,
    cache: dict[str, dict[str, dict[str, int]]] | None = None,
):
    """Generate the list of plots files for a `tier.simid`."""
    if tier == "cvt":
        return [
            patterns.plot_tier_cvt_observables_filename(config, simid=simid),
        ]
    if tier == "hit":
        return [
            patterns.plot_tier_hit_observables_filename(config, simid=simid),
        ]
    if tier == "opt":
        return [
            patterns.plot_tier_opt_observables_filename(config, simid=simid),
        ]
    if tier == "stp":
        files = [
            patterns.plot_tier_stp_vertices_filename(config, simid=simid),
            patterns.plot_geom_rendering_filename(config, simid=simid),
        ]
        # HPGe mass comparison plot is only produced for the L200 geometry
        if (
            dbetto.utils.load_dict(patterns.geom_template_config_filename(config))[
                "executable"
            ]
            == "legend-pygeom-l200"
        ):
            files.append(patterns.plot_geom_hpge_mass_filename(config, simid=simid))
        return files
    if tier == "par":
        # HPGe drift-time map plots, a byproduct of the par step; only produced
        # when PSD is simulated in the hit tier
        if not simulates_hpge_psd(config):
            return []
        if cache is None:
            cache = build_hpge_modeling_cache(config)
        files = gen_list_of_dtmap_plots_outputs(config, simid, cache=cache)
        files.extend(gen_list_of_currmod_plots_outputs(config, simid, cache=cache))
        if get_tier_settings(config, "hit").simulate_psd_with_psl:
            files.extend(
                gen_list_of_superpulses_uniformity_plots_outputs(
                    config, simid, cache=cache
                )
            )
        return files
    return []


# simid independent stuff


def get_simlist_exclude(config: SimflowConfig) -> set[str]:
    r"""Get the items in ``config.simlist_exclude``.

    The option has the same format as ``simlist`` (see
    :func:`~legendsimflow.metadata.expand_simlist`), so ``~simlists:NAME`` items
    are expanded. Items are ``<tier>.<simid>`` or a bare ``<simid>``, which
    excludes the `simid` in any tier.
    """
    return set(expand_simlist(config, config.simlist_exclude or []))


def add_tier_prefix(simlist: Iterable[str], make_steps: Sequence[str]) -> list[str]:
    r"""Turn bare `simid`\ s of an expanded simlist into ``<tier>.<simid>`` items.

    The tier is the latest simid-scoped step in `make_steps`.
    """
    tier = next(
        (
            t
            for t in reversed(STEPS_ORDERED)
            if t in make_steps and t not in ("vtx", "par")
        ),
        None,
    )
    out = []
    for item in simlist:
        if "." not in item:
            if tier is None:
                msg = (
                    "simflow-config.simlist",
                    f"cannot infer the tier of '{item}', no simid-scoped step in make_steps",
                )
                raise SimflowConfigError(*msg)
            out.append(f"{tier}.{item}")
        else:
            out.append(item)
    return out


def is_excluded(exclude: set[str], simid: str, tier: str | None = None) -> bool:
    """Check if a `simid` (optionally in a `tier`) is in the set of excluded items."""
    return simid in exclude or (tier is not None and f"{tier}.{simid}" in exclude)


def gen_list_of_all_simids(config: SimflowConfig) -> list[str]:
    r"""Generate a list of all `simid`\ s defined in the simflow.

    The list is generated by querying the ``stp`` tier configuration. The
    `simid`\ s listed in ``config.simlist_exclude`` are left out.
    """
    exclude = get_simlist_exclude(config)
    return [s for s in get_simconfig(config, "stp") if s not in exclude]


def gen_list_of_all_simid_outputs(config: SimflowConfig, tier: str) -> list[Path]:
    r"""Generate a list of all files that belong to a `tier`."""
    mlist = []
    slist = gen_list_of_all_simids(config)
    for simid in slist:
        mlist += gen_list_of_simid_outputs(config, tier, simid)

    return mlist


def gen_list_of_all_plots_outputs(
    config: SimflowConfig,
    tier: str,
    cache: dict[str, dict[str, dict[str, int]]] | None = None,
) -> list[Path]:
    r"""Generate a list of all plot files that belong to a `tier`."""
    # the cache does not depend on the simid: build it once for all of them
    if cache is None and tier == "par" and simulates_hpge_psd(config):
        cache = build_hpge_modeling_cache(config)

    mlist = []
    for simid in gen_list_of_all_simids(config):
        mlist += gen_list_of_plots_outputs(config, tier, simid, cache=cache)

    return mlist


def gen_list_of_all_simids_matching(config: SimflowConfig, pattern: str) -> list[str]:
    r"""Filter :func:`gen_list_of_all_simids` by a glob-style `pattern`.

    Uses :func:`fnmatch.fnmatch` semantics. Raises if nothing matches: a
    silently-empty match set would make the A/E correction input list empty,
    which severs the DAG edge that pulls the pre-correction hit build into
    existence at all, and the feature would silently no-op.
    """
    matches = [s for s in gen_list_of_all_simids(config) if fnmatch.fnmatch(s, pattern)]
    if not matches:
        msg = (
            f"no simid matches pattern {pattern!r}; "
            "cannot compute the A/E energy correction"
        )
        raise SimflowConfigError(msg, "pars.aoemeanmod.settings.simid_regex")
    return matches


def gen_list_of_simid_precorr_hit_outputs(
    config: SimflowConfig, simid: str
) -> list[Path]:
    """Generate the list of temporary pre-correction hit output files for a `simid`."""
    n_jobs = get_simid_njobs(config, simid)
    return patterns.output_simid_precorr_hit_filenames(config, n_jobs, simid=simid)


def gen_list_of_precorr_hit_outputs_matching(
    config: SimflowConfig, pattern: str
) -> list[Path]:
    """All temp pre-correction hit output files across simids matching `pattern`."""
    files: list[Path] = []
    for simid in gen_list_of_all_simids_matching(config, pattern):
        files += gen_list_of_simid_precorr_hit_outputs(config, simid)
    return files


def gen_list_of_all_plots(
    config: SimflowConfig, cache: dict[str, dict[str, dict[str, int]]] | None = None
) -> list[Path]:
    r"""Generate a list of all plot files across all active `make_steps`.

    Iterates over :func:`gen_list_of_all_plots_outputs` for every tier in
    ``config.make_steps``.
    """
    files = []
    for tier in config.make_steps:
        files.extend(gen_list_of_all_plots_outputs(config, tier, cache=cache))
    return files


def crystal_meta(config: SimflowConfig, diode_meta: AttrsDict) -> AttrsDict:
    """Get the crystal metadata starting from the diode metadata."""
    ids = {"bege": "B", "coax": "C", "ppc": "P", "icpc": "V"}
    crystal_name = (
        ids[diode_meta.type]
        + format(diode_meta.production.order, "02d")
        + diode_meta.production.crystal
    )
    crystal_db = config.metadata.hardware.detectors.germanium.crystals
    if crystal_name in crystal_db:
        return crystal_db[crystal_name]
    return None


def start_key(config: SimflowConfig, runid: str) -> str:
    """Get the start key for a runid."""
    _, period, run, datatype = runid.split("-")
    return config.metadata.datasets.runinfo[period][run][datatype].start_key


def pivot_detinfo(
    nested: Mapping[str, Mapping[str, Mapping[str, object]]],
    flags: Iterable[str] = (),
) -> dict[str, dict[str, dict[str, object]]]:
    """Pivot ``{runid: {det: {flag: value}}}`` into ``{flag: {runid: {det: value}}}``.

    Used to lay out the per-detector information as one ``detinfo`` file per
    flag (see :func:`legendsimflow.patterns.detinfo_filename`). Flags absent
    from an entry (e.g. non-geds detectors carry only ``usability``) simply do
    not contribute to the corresponding flag mapping. Each flag in `flags`
    instead maps every run in `nested`, also runs where no detector carries it
    (e.g. runs without HPGe detectors).
    """
    out: dict[str, dict[str, dict[str, object]]] = {
        flag: {runid: {} for runid in nested} for flag in flags
    }
    for runid, dets in nested.items():
        for det, entry in dets.items():
            for flag, value in entry.items():
                out.setdefault(flag, {}).setdefault(runid, {})[det] = value
    return out


def _hpge_is_modelable(
    config: SimflowConfig,
    name: str,
    usability: str,
    skip: Mapping[str, str],
    operational_voltage: int | None,
    tune_hpge_impurities_on_data: bool,
    psd_usability: str,
    min_voltage_above_depletion: int | None,
    tuned_hpges: Iterable[str] | None = None,
    use_default_impurity_curve: bool = False,
) -> bool:
    """Whether the HPGe `name` is valid for drift-time-map modeling.

    See :func:`gen_hpge_modeling_status` for the criteria.
    """
    # we don't model detectors that are OFF or AC because we need to tune the
    # models to valid L200 data
    if usability != "on":
        return False

    # explicitly excluded via the validity-based skip metadata
    if name in skip:
        return False

    # off detectors have no operational voltage
    if operational_voltage is None:
        return False

    try:
        diode = config.metadata.hardware.detectors.germanium.diodes[name]
    except (KeyError, AttributeError, FileNotFoundError):
        return False

    if tune_hpge_impurities_on_data:
        # the impurity tuning needs valid PSD data, not the depletion voltage
        if psd_usability != "valid":
            return False
    elif tuned_hpges is not None:
        # the tuned impurity model provides the depletion voltage
        if name not in tuned_hpges:
            return False
    else:
        # detectors without a depletion voltage in the metadata are not modeled
        try:
            depletion_voltage = diode.characterization.l200_site.depletion_voltage_in_V
        except AttributeError:
            return False

        if depletion_voltage is None:
            return False

        if operational_voltage < depletion_voltage + min_voltage_above_depletion:
            return False

    return use_default_impurity_curve or _has_impurity_curve(config, diode)


def _has_impurity_curve(config: SimflowConfig, diode: AttrsDict) -> bool:
    """Whether the crystal metadata has an impurity curve for the diode slice."""
    # same check as load_detector_metadata() in LegendSimflow.jl
    m = crystal_meta(config, diode)
    return (
        m is not None
        and "impurity_curve" in m
        and diode.production.slice in m.get("slices", {})
    )


def default_impurity_curve(config: SimflowConfig) -> AttrsDict | None:
    """Return the impurity curve for HPGes without one in the crystal metadata.

    The ``default_impurity_curve`` of the ``modeling`` par settings, entry
    ``tuned_on_data`` when the impurities are tuned on data or with a tuned
    impurity model, ``depletion_voltage_only`` otherwise. ``None`` when
    ``use_default_impurity_curve`` is off or the entry is null: such detectors
    are then not modeled.
    """
    modeling = get_par_settings(config, "modeling")
    if not modeling.use_default_impurity_curve:
        return None
    tuned = (
        get_tier_settings(config, "hit").tune_hpge_impurities_on_data
        or "hpge_impurity_model" in config.paths
    )
    return modeling.default_impurity_curve[
        "tuned_on_data" if tuned else "depletion_voltage_only"
    ]


def gen_hpge_modeling_status(
    config: SimflowConfig, runid: str
) -> dict[str, dict[str, bool | int | None]]:
    """Assess every HPGe deployed in `runid` for drift-time-map modeling.

    Iterates over the germanium detectors deployed in `runid` (via the LEGEND
    channelmap) and records, for each, whether it is valid for modeling along
    with the quantities needed downstream. Returns a mapping

    .. code-block::

        {
          'V00048A': {
            'is_modelable': True,
            'operational_voltage_in_V': 4200,
            'usability': 'on',
          },
          ...
        }

    A detector ``is_modelable`` when all of the following hold: it is ``ON``
    (i.e. not OFF or AC), it is not listed in the validity-based skip metadata
    ``simprod/config/pars/{experiment}/geds/skip/`` for `runid`, it has an
    operational voltage, and its crystal metadata provides an impurity curve.
    The last criterion is dropped when :func:`default_impurity_curve` gives a
    curve for the production: detectors without one then get that curve.
    Further criteria depend on the ``tune_hpge_impurities_on_data`` hit-tier setting
    (default ``False``):

    - ``True``: the PSD status (``analysis.psd.status.low_aoe`` in the channel
      map, ``valid`` if absent) is ``valid``.
    - ``False``, with a tuned impurity model (``paths.hpge_impurity_model``):
      the detector has an entry in the impurity model file.
    - ``False``, without a tuned impurity model: the detector is operated at
      least ``min_voltage_above_depletion_in_V`` (default 100 V, configurable
      via the ``modeling`` par settings) above its depletion voltage
      (``characterization.l200_site.depletion_voltage_in_V`` in the diode
      metadata).

    ``operational_voltage_in_V`` is ``None`` for detectors with no operational
    voltage (e.g. off detectors). ``usability`` is the ``analysis.usability``
    field of the channel map.

    Warning
    -------
    This function is expensive in terms of filesystem I/O! Do not call it
    multiple times or in hot loops.
    """
    timestamp = start_key(config, runid)
    metadata = config.metadata
    chmap = metadata.channelmap(timestamp)

    skip = simpars(metadata, "geds.skip", runid, config.experiment, default={})

    tune_hpge_impurities_on_data = get_tier_settings(
        config, "hit"
    ).tune_hpge_impurities_on_data
    modeling = get_par_settings(config, "modeling")
    has_default_curve = default_impurity_curve(config) is not None
    min_voltage_above_depletion = None
    tuned_hpges = None
    if not tune_hpge_impurities_on_data:
        if "hpge_impurity_model" in config.paths:
            tuned_hpges = set(dbetto.utils.load_dict(config.paths.hpge_impurity_model))
        else:
            min_voltage_above_depletion = modeling.min_voltage_above_depletion_in_V

    opvs = metadata.hardware.configuration.opvs.on(timestamp)

    status = {}
    for _, hpge in chmap.group("system").get("geds", {}).items():
        name = hpge.name

        # off detectors (and others without a bias) have no operational voltage
        try:
            operational_voltage = int(opvs[name].operational_voltage_in_V)
        except KeyError:
            operational_voltage = None

        # same convention as gen_list_of_all_usabilities()
        try:
            psd_usability = chmap[name].analysis.psd.status.low_aoe
        except AttributeError:
            psd_usability = "valid"

        usability = chmap[name].analysis.usability
        status[name] = {
            "is_modelable": _hpge_is_modelable(
                config,
                name,
                usability,
                skip,
                operational_voltage,
                tune_hpge_impurities_on_data,
                psd_usability,
                min_voltage_above_depletion,
                tuned_hpges,
                has_default_curve,
            ),
            "operational_voltage_in_V": operational_voltage,
            "usability": usability,
        }

    return status


def gen_list_of_hpges_valid_for_modeling(
    config: SimflowConfig, runid: str
) -> list[str]:
    """Make a sorted list of HPGe detectors for which we want to compute a model.

    Convenience wrapper over :func:`gen_hpge_modeling_status` returning the
    sorted names of the detectors that are valid for modeling in `runid` (see
    that function for the criteria).

    Warning
    -------
    This function is expensive in terms of filesystem I/O! Do not call it
    multiple times or in hot loops.
    """
    status = gen_hpge_modeling_status(config, runid)
    hpges = sorted(name for name, entry in status.items() if entry["is_modelable"])

    if len(hpges) == 0:
        msg = f"the list of HPGes valid for drift-time map generation in {runid} is empty!"
        log.warning(msg)

    return hpges


def gen_list_of_all_hpges_valid_for_modeling(
    config: SimflowConfig,
) -> dict[str, dict[str, dict[str, bool | int | None]]]:
    """Generate the modeling status of every HPGe detector, for every runid.

    Assesses all deployed HPGe detectors for each runid via
    :func:`gen_hpge_modeling_status`. Returns the following dictionary:

    .. code-block::

        {
          'l200-p03-r000-phy': {
            'V00048A': {
              'is_modelable': True,
              'operational_voltage_in_V': 4200,
              'usability': 'on',
            },
            ...
          },
          ...
        }

    i.e. a mapping ``runid -> hpge -> {"is_modelable": flag,
    "operational_voltage_in_V": voltage, "usability": usability}`` covering
    both modelable and non-modelable detectors. Filter on ``is_modelable`` to recover the
    detectors valid for modeling.

    Warns once for each modelable detector taller than 50 mm that has no
    impurity curve in the crystal metadata and gets a constant
    :func:`default_impurity_curve`.
    """
    all_runids = set()
    for simid in gen_list_of_all_simids(config):
        all_runids.update(get_runlist(config, simid))

    status = {
        runid: gen_hpge_modeling_status(config, runid) for runid in sorted(all_runids)
    }

    curve = default_impurity_curve(config)
    if curve is not None and curve.model == "constant_boule":
        modelable = {
            name
            for dets in status.values()
            for name, entry in dets.items()
            if entry["is_modelable"]
        }
        for name in sorted(modelable):
            diode = config.metadata.hardware.detectors.germanium.diodes[name]
            if (
                not _has_impurity_curve(config, diode)
                and diode.geometry.height_in_mm > 50
            ):
                log.warning(
                    "%s is %s mm tall and has no impurity curve in the crystal "
                    "metadata: it is modeled with a constant impurity density, "
                    "which neglects the impurity gradient along the detector axis",
                    name,
                    diode.geometry.height_in_mm,
                )

    return status


def build_hpge_modeling_cache(
    config: SimflowConfig,
) -> dict[str, dict[str, dict[str, int]]]:
    """Build the ``cache`` accepted by the aggregation functions below.

    Maps ``runid -> hpge -> {"operational_voltage_in_V": voltage}`` for the
    detectors valid for modeling. Same as what ``smk_load_hpge_cache()``
    returns from the ``cache_modelable_hpges`` checkpoint output, to be
    preferred inside the workflow. Expensive: build it once and pass it around.
    """
    return {
        runid: {
            hpge: {"operational_voltage_in_V": entry["operational_voltage_in_V"]}
            for hpge, entry in dets.items()
            if entry["is_modelable"]
        }
        for runid, dets in gen_list_of_all_hpges_valid_for_modeling(config).items()
    }


def gen_list_of_all_usabilities(
    config: SimflowConfig,
    runids: Iterable[str] | None = None,
) -> AttrsDict[str, AttrsDict[str, dict]]:
    """Generate a usability mapping for all detectors and all runs defined in the Simflow.

    Use this function to build a cache to avoid repeated metadata lookups.
    Returns the following dictionary:

    .. code-block::

        {
          'l200-p03-r000-phy': {
            'V00048A': {
              'usability': 'on',
              'rawid': 1084803,
              'psd_usability': 'valid',
              'crystal_metadata_usability': 'valid',
            },
            ...
          },
          ...
        }

    ``rawid`` is the ``daq.rawid`` field in the channel map of the run. It
    changes when channels are recabled. The result also covers the runs that
    random coincidences are drawn from (``random_coincidence_runid`` in the evt
    tier settings).

    ``psd_usability`` is the ``psd.status.low_aoe`` field in the channel map
    status for germanium detectors (encoded later via
    ``legendsimflow.metadata.PSD_USABILITY_CODE``). If the field is absent it
    defaults silently to ``"valid"``; if it has an unexpected value a warning
    is emitted and it also defaults to ``"valid"``.

    ``crystal_metadata_usability`` is the crystal metadata usability for
    germanium detectors (see :func:`get_hpge_crystal_metadata_usability`); it is
    ``None`` when the information is not available in the metadata.

    Parameters
    ----------
    config
        Simflow configuration object.
    runids
        Runs to query. By default, all the runs required by the Simflow
        (this needs the ``simprod`` metadata).

    """
    if runids is not None:
        all_runids = set(runids)
    else:
        all_runids = set()
        for simid in gen_list_of_all_simids(config):
            all_runids.update(get_runlist(config, simid))

        rc_runid = get_tier_settings(config, "evt").random_coincidence_runid
        if isinstance(rc_runid, Mapping):
            all_runids.update(rc_runid.values())
        elif rc_runid is not None:
            all_runids.add(rc_runid)

    out_dict = {}
    # sorted, so that the cache files written from the result are the same bytes
    # for the same metadata
    for runid in sorted(all_runids):
        out_dict[runid] = {}
        rinfo = runinfo(config.metadata, runid)
        chmap = config.metadata.channelmap(rinfo.start_key)
        for chname in chmap:
            if "analysis" in chmap[chname]:
                usability = chmap[chname].analysis.usability

                entry = {"usability": usability, "rawid": chmap[chname].daq.rawid}
                if chmap[chname].system == "geds":
                    psd_usability = "valid"
                    try:
                        psd_status = chmap[chname].analysis.psd.status.low_aoe
                        try:
                            encode_psd_usability(psd_status)  # validate
                            psd_usability = psd_status
                        except KeyError:
                            msg = f"unexpected psd.status.low_aoe value {psd_status!r} for {chname} in {runid}, defaulting to valid"
                            log.warning(msg)
                    except AttributeError:
                        pass
                    entry["psd_usability"] = psd_usability
                    entry["crystal_metadata_usability"] = (
                        get_hpge_crystal_metadata_usability(config, chname)
                    )

                out_dict[runid][chname] = entry

    return AttrsDict(out_dict)


def gen_list_of_all_runids(config) -> set[str]:
    """The full list of runids required in the Simflow."""
    return {
        runid
        for simid in gen_list_of_all_simids(config)
        for runid in get_runlist(config, simid)
    }


def get_hpge_crystal_metadata_usability(config: SimflowConfig, hpge: str) -> str | None:
    """Get the crystal metadata usability for an HPGe detector.

    Reads ``hardware.detectors.germanium.crystals[...].slices[...].status`` for
    the slice the detector was cut from. Returns ``None`` if the information is
    not available in the metadata.
    """
    try:
        diode = config.metadata.hardware.detectors.germanium.diodes[hpge]
        crystal = crystal_meta(config, diode)
        if crystal is None:
            return None
        return crystal.slices[diode.production.slice].status
    except (KeyError, AttributeError, FileNotFoundError):
        return None


def gen_list_of_dtmaps(
    config: SimflowConfig,
    runid: str,
    cache: dict[str, dict[str, dict[str, int]]] | None = None,
) -> list[Path]:
    """Generate the list of HPGe drift-time map files for a `runid`."""
    if cache is None:
        hpges = gen_list_of_hpges_valid_for_modeling(config, runid)
        opvs = config.metadata.hardware.configuration.opvs.on(start_key(config, runid))
        return [
            patterns.output_dtmap_filename(
                config,
                hpge_detector=hpge,
                hpge_voltage=int(opvs[hpge].operational_voltage_in_V),
            )
            for hpge in hpges
        ]
    hpge_voltages = cache[runid]
    return [
        patterns.output_dtmap_filename(
            config,
            hpge_detector=hpge,
            hpge_voltage=entry["operational_voltage_in_V"],
        )
        for hpge, entry in hpge_voltages.items()
    ]


def gen_list_of_dtmap_info_files(
    config: SimflowConfig,
    cache: Mapping[str, Mapping[str, Mapping[str, int]]],
) -> list[Path]:
    """Deduplicated list of HPGe SSD-modeling info sidecars for the modeling `cache`."""
    seen: dict[str, Path] = {}
    for dets in cache.values():
        for hpge, entry in dets.items():
            path = patterns.output_dtmap_info_filename(
                config,
                hpge_detector=hpge,
                hpge_voltage=entry["operational_voltage_in_V"],
            )
            seen[str(path)] = path
    return list(seen.values())


def collect_hpge_ssd_modeling_info(
    config: SimflowConfig,
    cache: Mapping[str, Mapping[str, Mapping[str, int]]],
) -> dict[str, dict[str, dict[str, object]]]:
    """Aggregate the HPGe SSD-modeling sidecars into a ``runid -> detector -> {scalars}`` mapping."""
    # a single sidecar is shared by every runid operating a detector at the same
    # voltage, so cache each file's contents to read it from disk only once
    loaded: dict[str, dict[str, object]] = {}
    out: dict[str, dict[str, dict[str, object]]] = {}
    for runid, dets in cache.items():
        for hpge, entry in dets.items():
            path = patterns.output_dtmap_info_filename(
                config,
                hpge_detector=hpge,
                hpge_voltage=entry["operational_voltage_in_V"],
            )
            key = str(path)
            if key not in loaded:
                loaded[key] = dict(dbetto.utils.load_dict(path))
            out.setdefault(runid, {})[hpge] = dict(loaded[key])
    return out


def gen_list_of_merged_dtmaps(
    config: SimflowConfig, simid: str, has_psd=True
) -> list[Path]:
    r"""Generate the list of (merged) HPGe drift-time map files for all requested `runid`\ s."""
    if not has_psd:
        return []

    return [
        patterns.output_dtmap_merged_filename(config, runid=runid)
        for runid in get_runlist(config, simid)
    ]


def gen_list_of_ideal_psls(
    config: SimflowConfig,
    runid: str,
    cache: dict[str, dict[str, dict[str, int]]] | None = None,
) -> list[Path]:
    """Generate the list of ideal HPGe pulse-shape library files for a `runid`.

    If ``cache`` is provided, it must be the modelable-HPGe cache produced by
    :func:`gen_list_of_all_hpges_valid_for_modeling` and avoids repeated
    metadata lookups.
    """
    if cache is None:
        hpges = gen_list_of_hpges_valid_for_modeling(config, runid)
        opvs = config.metadata.hardware.configuration.opvs.on(start_key(config, runid))
        return [
            patterns.output_ideal_psl_filename(
                config,
                hpge_detector=hpge,
                hpge_voltage=int(opvs[hpge].operational_voltage_in_V),
            )
            for hpge in hpges
        ]
    hpge_voltages = cache[runid]
    return [
        patterns.output_ideal_psl_filename(
            config,
            hpge_detector=hpge,
            hpge_voltage=entry["operational_voltage_in_V"],
        )
        for hpge, entry in hpge_voltages.items()
    ]


def gen_list_of_realistic_psls(
    config: SimflowConfig,
    runid: str,
    cache: dict[str, dict[str, dict[str, int]]] | None = None,
    simulate_psd_with_psl: bool = True,
) -> list[Path]:
    """Generate the list of realistic HPGe pulse-shape library files for a `runid`.

    If ``cache`` is provided, it must be the modelable-HPGe cache produced by
    :func:`gen_list_of_all_hpges_valid_for_modeling` and avoids repeated
    metadata lookups.
    """
    files = []
    if not simulate_psd_with_psl:
        return []

    hpges = (
        gen_list_of_hpges_valid_for_modeling(config, runid)
        if cache is None
        else cache[runid].keys()
    )
    for hpge in hpges:
        files.append(
            patterns.output_realistic_psl_filename(
                config, runid=runid, hpge_detector=hpge
            )
        )

    return files


def gen_list_of_merged_realistic_psls(
    config: SimflowConfig, simid: str, simulate_psd_with_psl: bool = True
) -> list[Path]:
    r"""Generate the list of (merged) HPGe PSL files for all requested `runid`\ s."""
    if not simulate_psd_with_psl:
        return []

    return [
        patterns.output_realistic_psl_merged_filename(config, runid=runid)
        for runid in get_runlist(config, simid)
    ]


def gen_list_of_dtmap_plots_outputs(
    config: SimflowConfig,
    simid: str,
    cache: dict[str, dict[str, dict[str, int]]] | None = None,
) -> list[Path]:
    """Generate the list of HPGe drift-time map plot outputs."""
    files = set()
    for runid in get_runlist(config, simid):
        if cache is None:
            hpges = gen_list_of_hpges_valid_for_modeling(config, runid)
            opvs = config.metadata.hardware.configuration.opvs.on(
                start_key(config, runid)
            )
            for hpge in hpges:
                files.add(
                    patterns.plot_dtmap_filename(
                        config,
                        hpge_detector=hpge,
                        hpge_voltage=int(opvs[hpge].operational_voltage_in_V),
                    )
                )
        else:
            for hpge, entry in cache[runid].items():
                files.add(
                    patterns.plot_dtmap_filename(
                        config,
                        hpge_detector=hpge,
                        hpge_voltage=entry["operational_voltage_in_V"],
                    )
                )
    return list(files)


def gen_list_of_all_modelable_hpges(
    cache: Mapping[str, Mapping[str, Mapping[str, int]]],
) -> list[str]:
    """Union, across all cached runids, of modelable HPGe detector names.

    The A/E energy correction is run-independent, so (unlike currmod/elecmod)
    it is computed once per detector across the whole Simflow rather than per
    `runid`.
    """
    dets: set[str] = set()
    for runid_dets in cache.values():
        dets.update(runid_dets.keys())
    return sorted(dets)


def gen_list_of_aoemeanmods(
    config: SimflowConfig, cache: Mapping[str, Mapping[str, Mapping[str, int]]]
) -> list[Path]:
    """Generate the list of per-detector A/E energy-correction files for the merge rule."""
    return [
        patterns.output_aoemeanmod_filename(config, hpge_detector=hpge)
        for hpge in gen_list_of_all_modelable_hpges(cache)
    ]


def gen_list_of_currmods(
    config: SimflowConfig,
    runid: str,
    cache: dict[str, dict[str, dict[str, int]]] | None = None,
) -> list[Path]:
    """Generate the list of HPGe current model parameter files for a `runid`."""
    hpges = (
        gen_list_of_hpges_valid_for_modeling(config, runid)
        if cache is None
        else cache[runid].keys()
    )
    return [
        patterns.output_currmod_filename(config, hpge_detector=hpge, runid=runid)
        for hpge in hpges
    ]


def gen_list_of_merged_currmods(
    config: SimflowConfig, simid: str, has_psd: bool = True
) -> list[Path]:
    r"""Generate the list of (merged) HPGe current model parameter files for all requested `runid`\ s."""
    if not has_psd:
        return []

    return [
        patterns.output_currmod_merged_filename(config, runid=runid)
        for runid in get_runlist(config, simid)
    ]


def gen_list_of_elecmods(
    config: SimflowConfig,
    runid: str,
    cache: dict[str, dict[str, dict[str, int]]] | None = None,
) -> list[Path]:
    """Generate the list of HPGe electronics model parameter files for a `runid`."""
    hpges = (
        gen_list_of_hpges_valid_for_modeling(config, runid)
        if cache is None
        else cache[runid].keys()
    )
    return [
        patterns.output_elecmod_filename(config, hpge_detector=hpge, runid=runid)
        for hpge in hpges
    ]


def gen_list_of_merged_elecmods(config: SimflowConfig, simid: str) -> list[Path]:
    r"""Generate the list of HPGe electronics model parameter files for all requested `runid`\ s."""
    return [
        patterns.output_elecmod_merged_filename(config, runid=runid)
        for runid in get_runlist(config, simid)
    ]


def gen_list_of_elecmod_scans(config: SimflowConfig, cache: dict) -> list[Path]:
    r"""Generate the list of HPGe electronics model scan files."""
    return [
        patterns.output_elecmod_scan_filename(config, hpge_detector=hpge_detector)
        for hpge_detector in gen_list_of_all_modelable_hpges(cache)
    ]


def gen_list_of_tuning_simids(config: SimflowConfig) -> list[str]:
    r"""The `simid`\ s used to tune the HPGe impurities.

    Those named in ``config.simlist`` (items are ``<tier>.<simid>``, ``<simid>`` or
    ``~simlists:NAME``, see :func:`process_simlist`), or all the `simid`\ s of
    the Simflow when the simlist is ``all``.
    """
    simlist = config.simlist
    if simlist in ("all", "*"):
        return list(gen_list_of_all_simids(config))
    simlist = expand_simlist(config, simlist)
    exclude = get_simlist_exclude(config)
    items = [item.rpartition(".") for item in simlist]
    return [
        simid.strip()
        for tier, _, simid in items
        if not is_excluded(exclude, simid.strip(), tier.strip() or None)
    ]


def gen_list_of_merged_drift_time_scans(config: SimflowConfig) -> list[Path]:
    """Generate the list of merged drift-time scan files, one per tuning `simid`."""
    return [
        patterns.output_drift_time_scan_merged_filename(config, simid=simid)
        for simid in gen_list_of_tuning_simids(config)
    ]


def gen_list_of_currmod_plots_outputs(
    config: SimflowConfig,
    simid: str,
    cache: dict[str, dict[str, dict[str, int]]] | None = None,
) -> list[Path]:
    """Generate the list of HPGe current-pulse model plot outputs."""
    files = []
    for runid in get_runlist(config, simid):
        hpges = (
            gen_list_of_hpges_valid_for_modeling(config, runid)
            if cache is None
            else cache[runid].keys()
        )
        for hpge in hpges:
            files.append(
                patterns.plot_currmod_filename(config, hpge_detector=hpge, runid=runid)
            )

    return files


def gen_list_of_superpulses_uniformity_plots_outputs(
    config: SimflowConfig, simid: str, cache: dict[str, dict[str, int]] | None = None
) -> list[Path]:
    """Generate the list of superpulse response uniformity plot outputs."""
    files = []
    for runid in get_runlist(config, simid):
        hpges = (
            gen_list_of_hpges_valid_for_modeling(config, runid)
            if cache is None
            else cache[runid].keys()
        )
        for hpge in hpges:
            files.append(
                patterns.plot_superpulses_uniformity_filename(
                    config, build_per_runid=True, hpge_detector=hpge, runid=runid
                )
            )
    return files


def gen_list_of_eresmods(config: SimflowConfig, simid: str) -> list[Path]:
    r"""Generate the list of HPGe energy resolution model parameter files for all requested `runid`\ s."""
    return [
        patterns.output_eresmod_filename(config, runid=runid)
        for runid in get_runlist(config, simid)
    ]


def gen_list_of_aoeresmods(config: SimflowConfig, simid: str) -> list[Path]:
    r"""Generate the list of HPGe A/E resolution model parameter files for all requested `runid`\ s."""
    return [
        patterns.output_aoeresmod_filename(config, runid=runid)
        for runid in get_runlist(config, simid)
    ]


def gen_list_of_psdcuts(config: SimflowConfig, simid: str) -> list[Path]:
    r"""Generate the list of HPGe PSD cut value files for all requested `runid`\ s."""
    return [
        patterns.output_psdcuts_filename(config, runid=runid)
        for runid in get_runlist(config, simid)
    ]


def gen_list_of_all_par_outputs(config: SimflowConfig) -> list[Path]:
    """Generate the list of all (non-plot) ``par`` step output files in the Simflow.

    The HPGe files (the modelable-HPGe cache and the observables models) are
    read only by the ``hit`` tier and its pulse shape simulation, so they are
    included only if the ``evt`` tier does not skip the ``hit`` tier
    (``skip_hit``). The merged pulse shape simulation files are also gated by
    the ``hit`` tier settings that enable it.
    """
    has_hit = not get_tier_settings(config, "evt").skip_hit
    has_psd = simulates_hpge_psd(config)
    has_psl = has_hit and get_tier_settings(config, "hit").simulate_psd_with_psl
    flags = ["usability", "rawid", "psd_usability", "crystal_metadata_usability"]
    if has_hit:
        flags += ["is_modelable", "operational_voltage_in_V"]
    files: list[Path] = [patterns.detinfo_filename(config, flag) for flag in flags]
    if has_psd:
        files.append(patterns.detinfo_filename(config, "hpge_ssd_modeling"))
    for simid in gen_list_of_all_simids(config):
        files.append(patterns.simstat_part_filename(config, simid=simid))
        files.extend(gen_list_of_merged_dtmaps(config, simid, has_psd=has_psd))
        files.extend(gen_list_of_merged_currmods(config, simid, has_psd=has_psd))
        files.extend(
            gen_list_of_merged_realistic_psls(
                config, simid, simulate_psd_with_psl=has_psl
            )
        )
        if has_hit:
            files.extend(gen_list_of_eresmods(config, simid))
            files.extend(gen_list_of_aoeresmods(config, simid))
            files.extend(gen_list_of_psdcuts(config, simid))
    return files


# tier cvt
def gen_list_of_all_tier_cvt_outputs(config: SimflowConfig, **kwargs) -> list[Path]:
    """Generate the list of all ``cvt`` tier files in the Simflow."""
    return [
        patterns.output_tier_cvt_filename(config, simid=simid, **kwargs)
        for simid in gen_list_of_all_simids(config)
    ]


# tier pdf
def builds_l200data_pdfs(config: SimflowConfig) -> bool:
    """Whether the LEGEND-200 data is histogrammed in the ``pdf`` tier.

    True with the ``build_l200data_pdfs`` setting of the ``pdf`` tier and
    ``paths.l200data`` set.
    """
    return bool(
        get_tier_settings(config, "pdf").build_l200data_pdfs
        and config.paths.get("l200data")
    )


def gen_list_of_all_tier_pdf_outputs(config: SimflowConfig, **kwargs) -> list[Path]:
    """Generate the list of all ``pdf`` tier files in the Simflow.

    With :func:`builds_l200data_pdfs`, the data histograms merged over all
    runs of the Simflow are included.
    """
    files = [
        patterns.output_tier_pdf_filename(config, simid=simid, **kwargs)
        for simid in gen_list_of_all_simids(config)
    ]
    if builds_l200data_pdfs(config):
        files.append(patterns.output_merged_l200data_pdf_filename(config))
    return files


def gen_list_of_all_l200data_pdf_outputs(config: SimflowConfig) -> list[Path]:
    """Generate the list of the data histograms of every run of the Simflow."""
    return [
        patterns.output_l200data_pdf_filename(config, runid=runid)
        for runid in sorted(gen_list_of_all_runids(config))
    ]


def process_simlist(
    config: SimflowConfig,
    simlist: Iterable[str] | None = None,
    make_steps: Sequence[str] | None = None,
    cache: dict[str, dict[str, dict[str, int]]] | None = None,
) -> list[Path]:
    """Produce a list of all output files that refer to a `simlist`.

    Each simlist item is ``<tier>.<simid>``, a bare ``<simid>`` (the latest
    tier in `make_steps` is used) or ``~simlists:NAME`` (see
    :func:`~legendsimflow.metadata.expand_simlist`). The tier is interpreted as the
    *latest* tier requested for that simid; outputs are produced cumulatively
    for all tiers up to (and including) that tier in `make_steps`.

    If any item reaches the ``pdf`` tier and :func:`builds_l200data_pdfs`, the
    data histograms merged over all runs of the Simflow are included once: they
    are the counterpart of every PDF, not of one simid.
    """
    if simlist is None:
        simlist = config.simlist
    if make_steps is None:
        make_steps = STEPS_ORDERED

    simlist = add_tier_prefix(expand_simlist(config, simlist), make_steps)

    exclude = get_simlist_exclude(config)

    mlist: list[Path] = []
    wants_pdf = False
    for line in simlist:
        parts = line.split(".")
        if len(parts) != 2:
            msg = (
                "simflow-config.simlist",
                f"item '{line}' is not in the format <tier>.<simid> or <simid>",
            )
            raise SimflowConfigError(*msg)

        tier = parts[0].strip()
        simid = parts[1].strip()

        if is_excluded(exclude, simid, tier):
            continue

        if tier not in make_steps:
            msg = (
                "simflow-config.simlist",
                f"unknown step or missing from 'make_steps': {tier!r}",
            )
            raise SimflowConfigError(*msg)

        _non_simid_steps = {"vtx", "par"}
        if tier in _non_simid_steps:
            msg = (
                "simflow-config.simlist",
                f"step {tier!r} does not produce simid-scoped outputs and cannot be used in the simlist",
            )
            raise SimflowConfigError(*msg)

        # cumulative: build all tiers up to the requested one
        for t in make_steps[: make_steps.index(tier) + 1]:
            # build the cache at most once, and share it across the simids
            if t == "par" and cache is None and simulates_hpge_psd(config):
                cache = build_hpge_modeling_cache(config)
            mlist += gen_list_of_plots_outputs(config, t, simid, cache=cache)

            if t in ("vtx", "par"):
                pass
            elif t in ("stp", "opt", "hit", "evt"):
                mlist += gen_list_of_simid_outputs(config, t, simid)
            elif t == "cvt":
                mlist.append(patterns.output_tier_cvt_filename(config, simid=simid))
            elif t == "pdf":
                mlist.append(patterns.output_tier_pdf_filename(config, simid=simid))
                wants_pdf = True

    if wants_pdf and builds_l200data_pdfs(config):
        mlist.append(patterns.output_merged_l200data_pdf_filename(config))

    return mlist
