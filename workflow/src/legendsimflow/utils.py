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

import functools
import hashlib
import inspect
import json
import logging
import os
import re
from collections.abc import Mapping, Sequence
from datetime import datetime
from numbers import Real
from pathlib import Path
from typing import Any

import awkward as ak
import dbetto
import h5py
import legenddataflowscripts as ldfs
import lgdo
import lh5
import numpy as np
import yaml
from dbetto import AttrsDict, TextDB
from git.exc import GitCommandError
from legendmeta import (
    HadesMetadata,
    Legend1000Metadata,
    LegendMetadata,
    MetadataRepository,
)
from numpy.typing import ArrayLike
from reboost.hpge.psd import _current_pulse_model as current_pulse_model

from . import SimflowConfig, defaults, nersc, patterns
from .exceptions import SimflowConfigError

log = logging.getLogger(__name__)


def _make_path(d, block="paths"):
    """Recursively convert the strings in a ``paths`` config block to paths."""
    for k, v in d.items():
        if isinstance(v, str):
            d[k] = Path(v).resolve()
        elif isinstance(v, dict):
            d[k] = _make_path(v, block=f"{block}.{k}")
        else:
            msg = f"{v!r} is neither a path nor a sub-block of paths"
            raise SimflowConfigError(msg, f"{block}.{k}")
    return d


def apply_path_defaults(paths: dict) -> None:
    """Set default values for optional path keys derived from ``paths.pars``.

    The following keys are optional in the Simflow configuration and, if
    absent, are derived from ``paths.pars``:

    - ``geom``: defaults to ``{paths.pars}/geom``
    - ``dtmaps``: defaults to ``{paths.pars}/hpge/dtmaps``

    Parameters
    ----------
    paths
        The ``paths`` section of the Simflow configuration, with all values
        already converted to :class:`pathlib.Path` objects.

    """
    if "geom" not in paths:
        paths["geom"] = paths["pars"] / "geom"
    if "dtmaps" not in paths:
        paths["dtmaps"] = paths["pars"] / "hpge/dtmaps"
    if "pulse_shape_lib" not in paths:
        paths["pulse_shape_lib"] = paths["pars"] / "hpge/pulse_shape_lib"


def _default_path_pairs(
    paths: dict, workflow_basedir: str | Path
) -> list[tuple[Path, Path]]:
    """Pair each ``paths`` entry with its default location from ``templates/default.yaml``."""
    template = Path(workflow_basedir).parent / "templates" / "default.yaml"
    if not template.is_file():
        return []

    default_cfg = yaml.safe_load(template.read_text())
    if not isinstance(default_cfg, dict):
        return []
    ldfs.subst_vars(
        default_cfg,
        var_values={"_": str(Path.cwd().resolve())},
        ignore_missing=True,
    )
    default_paths_d = default_cfg.get("paths", {})
    # mirrors apply_path_defaults() — geom/dtmaps are commented out by default
    if "pars" in default_paths_d:
        default_paths_d.setdefault("geom", str(Path(default_paths_d["pars"]) / "geom"))
        default_paths_d.setdefault(
            "dtmaps", str(Path(default_paths_d["pars"]) / "hpge/dtmaps")
        )

    candidates: list[tuple[Any, Any]] = []
    for tier_name, current in paths.get("tier", {}).items():
        candidates.append((current, (default_paths_d.get("tier") or {}).get(tier_name)))
    for key in ("pars", "macros", "geom", "dtmaps"):
        if key in paths:
            candidates.append((paths[key], default_paths_d.get(key)))

    # normalize away the NERSC /dvs_ro read-only mount: the canonical
    # filesystem location is /global, and using /dvs_ro here would force
    # the relative symlink target up to / and back down through the mount.
    return [
        (Path(nersc.undo_dvs_ro(str(c))), Path(nersc.undo_dvs_ro(str(d))))
        for c, d in candidates
        if d is not None
    ]


def load_simflow_config(prod_dir: str | Path) -> SimflowConfig:
    """Return the Simflow configuration of the production at `prod_dir`.

    Reads the ``simflow-config.yaml`` file of the production directory with
    :func:`init_simflow_context`: the defaults are filled, the paths resolved
    and the LEGEND metadata attached as ``config.metadata``.
    """
    return init_simflow_context(
        Path(prod_dir) / "simflow-config.yaml", workflow=None
    ).config


def remove_stale_path_links(
    paths: dict,
    workflow_basedir: str | Path,
    *,
    logger: logging.Logger | None = None,
) -> None:
    """Remove symlinks left at default locations by an earlier override.

    :func:`link_external_paths` puts a symlink at the default location of an
    overridden ``paths`` entry. When the entry is set back to its default,
    this symlink would send the output files into the other production, so it
    is removed with a warning. Must run before the paths are resolved, since
    :meth:`pathlib.Path.resolve` follows symlinks.

    Parameters
    ----------
    paths
        The ``paths`` section of the Simflow configuration, with ``$_``
        already substituted.
    workflow_basedir
        Snakemake workflow basedir, used to locate the default template.
    logger
        Logger to use for status messages. Defaults to the module logger.
    """
    log_ = logger if logger is not None else log

    for current, default in _default_path_pairs(paths, workflow_basedir):
        if not default.is_symlink():
            continue
        # `os.path.abspath` (not Path.resolve) on purpose: don't follow symlinks
        if os.path.abspath(current) == os.path.abspath(default):  # noqa: PTH100
            msg = (
                f"{default} is a symlink to {default.readlink()}, left from an earlier "
                "run where this path was overridden; removing it"
            )
            log_.warning(msg)
            default.unlink()


def link_external_paths(
    config: AttrsDict,
    workflow_basedir: str | Path,
    *,
    logger: logging.Logger | None = None,
) -> None:
    """Symlink user-overridden paths back into their default locations.

    When the user has manually overridden a ``paths.<key>`` entry in
    ``simflow-config.yaml`` to point outside the current production cycle
    (e.g. reusing the ``hit`` tier from another production), this function
    creates a symlink at the canonical default location pointing to the
    override. Snakemake rules keep reading ``config.paths.<key>``
    directly; the symlink only exists so the prod cycle's own
    ``generated/`` tree shows the external data in the standard layout.

    The default locations are computed from the simflow's own template at
    ``<workflow_basedir>/../templates/default.yaml``, with ``$_``
    substituted to the current working directory (the prod cycle root in
    the standard Snakemake invocation). Created symlinks are relative to
    the destination's parent, keeping the prod cycle portable.

    For each supported key:

    - if ``config.paths.<key>`` resolves to the default location, no
      override is in effect; any stale symlink at that location is removed;
    - otherwise a symlink is created (or refreshed) at the default
      location pointing to ``config.paths.<key>``.

    Real directories at the default location are never touched. The call
    is a safe no-op when ``<workflow_basedir>/../templates/default.yaml``
    does not exist.

    Supported keys (relative to ``paths``): every ``tier.<name>``,
    ``pars``, ``macros``, ``geom`` and ``dtmaps``. Default paths for
    ``geom`` and ``dtmaps`` fall back to ``<pars>/geom`` and
    ``<pars>/hpge/dtmaps`` when absent from the template (mirroring
    :func:`apply_path_defaults`).

    Parameters
    ----------
    config
        Simflow configuration as returned by :func:`init_simflow_context`.
    workflow_basedir
        Snakemake workflow basedir (``workflow.basedir`` in a Snakefile).
        Used only to locate the simflow's default template.
    logger
        Logger to use for status messages (e.g. the Snakemake logger when
        called from a Snakefile). Defaults to the module logger.

    """
    log_ = logger if logger is not None else log

    for current, default in _default_path_pairs(config.paths, workflow_basedir):
        # compare absolute paths without resolving symlinks: otherwise a
        # symlink we just installed at `default` would make resolve() equal
        # current and look like a "no override".
        # `os.path.abspath` (not Path.resolve) on purpose: don't follow symlinks
        if os.path.abspath(current) == os.path.abspath(default):  # noqa: PTH100
            if default.is_symlink():
                default.unlink()
            continue

        # current path is an override: ensure a symlink at the default points to it
        if default.is_symlink():
            if (default.parent / default.readlink()).resolve() == current.resolve():
                continue
            default.unlink()
        elif default.exists():
            msg = f"{default} is an existing non-symlink path; ignoring override -> {current}"
            log_.warning(msg)
            continue

        if not current.exists():
            msg = f"override target {current} does not exist; {default} will be a broken symlink"
            log_.warning(msg)
        elif not current.is_dir():
            msg = f"override target {current} is not a directory; linking anyway"
            log_.warning(msg)

        rel = Path(os.path.relpath(current, start=default.parent))
        default.parent.mkdir(parents=True, exist_ok=True)
        default.symlink_to(rel, target_is_directory=True)


def metadata_class(config: AttrsDict) -> type[MetadataRepository]:
    """Return the metadata class selected by the ``metadata_repo`` config key."""
    repo = config.get("metadata_repo")
    if repo == "legend-metadata":
        return LegendMetadata
    if repo == "legend1000-metadata":
        return Legend1000Metadata
    if repo == "hades-metadata":
        return HadesMetadata

    msg = f"got {repo!r}, must be 'legend-metadata', 'legend1000-metadata' or 'hades-metadata'"
    raise SimflowConfigError(msg, "metadata_repo")


def init_simflow_context(
    raw_config: dict | AttrsDict | str | Path,
    workflow=None,
    logger: logging.Logger | None = None,
) -> AttrsDict:
    """Pre-process and sanitize the Simflow configuration.

    Returns a dictionary with useful objects to be used in the Simflow
    Snakefiles (i.e. the "context"):

    - set default configuration fields;
    - substitute ``$_`` and environment variables;
    - convert to :class:`~dbetto.attrsdict.AttrsDict`;
    - cast filesystem paths to :class:`pathlib.Path`;
    - clone and configure the metadata repository selected by
      ``metadata_repo`` (see :func:`metadata_class`);
    - attach a :class:`~legendmeta.MetadataRepository` instance to the
      Simflow configuration;
    - export important environment variables.

    Parameters
    ----------
    raw_config
        Simflow configuration mapping or path to a configuration file.
    workflow
        Snakemake workflow instance. If None, occurrences of ``$_`` in the
        configuration will be replaced with the path to the current working
        directory.
    logger
        Logger to use for status messages (e.g. the Snakemake logger when
        called from a Snakefile). Defaults to the module logger.

    """
    log_ = logger if logger is not None else log
    if not raw_config:
        msg = "you must set a config file with --configfile"
        raise RuntimeError(msg)

    basedir = Path(workflow.basedir) if workflow is not None else Path().resolve()

    if isinstance(raw_config, (str, Path)):
        if workflow is None:
            basedir = Path(raw_config).resolve().parent
        raw_config = dbetto.utils.load_dict(raw_config)

    if not isinstance(raw_config, (AttrsDict, dict)):
        msg = "raw_config must be a dict, AttrsDict, or path to a config file"
        raise TypeError(msg)

    if isinstance(raw_config, AttrsDict) and isinstance(
        raw_config.get("metadata"), MetadataRepository
    ):
        config = raw_config
    else:
        raw_config = dict(raw_config)
        if "legend_metadata_version" in raw_config:
            log_.warning(
                "`legend_metadata_version` is deprecated; use `metadata_version` instead"
            )
            raw_config.setdefault(
                "metadata_version", raw_config["legend_metadata_version"]
            )
            del raw_config["legend_metadata_version"]
        raw_config = defaults.merge(raw_config, defaults.CONFIG)

        if workflow is None:
            ldfs.subst_vars(
                raw_config,
                var_values={"_": basedir},
                use_env=True,
                ignore_missing=False,
            )
        else:
            ldfs.workflow.utils.subst_vars_in_snakemake_config(workflow, raw_config)

        config = AttrsDict(raw_config)

        if workflow is not None:
            remove_stale_path_links(config.paths, workflow.basedir, logger=log_)

        # convert all strings in the "paths" block to pathlib.Path
        config["paths"] = _make_path(config.paths)

        # fill in optional paths derived from paths.pars
        apply_path_defaults(config["paths"])

        if "l200data" in config.paths:
            config["paths"]["l200data"] = nersc.dvs_ro(config, config.paths.l200data)

        metadata_cls = metadata_class(config)

        # NOTE: this will attempt a clone of the metadata, if the directory does not exist
        metadata = metadata_cls(config.paths.metadata, lazy=True)

        if config.metadata_version is not None:
            msg = f"checking out metadata version {config.metadata_version}"
            log_.info(msg)
            try:
                metadata.checkout(config.metadata_version)
            except GitCommandError as e:
                msg = f"could not checkout metadata version: {e}"
                log_.warning(msg)

        # legend1000-metadata holds only default records, the channels come
        # from the template geometry config (geom_config_extra is not applied)
        kwargs = {}
        if metadata_cls is Legend1000Metadata:
            from pygeoml1000.config import resolve_config  # noqa: PLC0415

            template = patterns.geom_template_config_filename(config)
            gconfig = dbetto.utils.load_dict(template)
            gconfig.pop("executable", None)
            dbetto.Props.subst_vars(
                gconfig, var_values={"_": template.parent.resolve()}
            )
            os.environ["LEGEND1000_METADATA"] = str(config.paths.metadata)
            kwargs["channels"] = list(resolve_config(gconfig)["channelmap"])

        # NOTE: read only path on NERSC, we are not going to modify the db
        # NOTE: don't use lazy=True, we need a fully functional TextDB
        config["metadata"] = metadata_cls(
            nersc.dvs_ro(config, config.paths.metadata), **kwargs
        )

    # make sure all simflow plots are made with a consistent style
    # I have verified only that this variable is visible in scripts (not shell directives)
    mpl_config_dir = (
        Path(__file__).resolve().parent
        if workflow is None
        else basedir / "src/legendsimflow"
    )
    os.environ["MPLCONFIGDIR"] = str(mpl_config_dir)

    if "_proctime" not in config:
        proctime = (
            "benchmark"
            if config.benchmark.enabled
            else datetime.now().strftime("%Y%m%dT%H%M%SZ")
        )
        config["_proctime"] = proctime

    return AttrsDict({"config": config, "basedir": basedir})


def setup_logdir_link(config: SimflowConfig) -> None:
    """Set up the timestamp-tagged directory for the workflow log files.

    Parameters
    ----------
    config
        Simflow configuration object.

    """
    logdir = Path(config.paths.log)
    logdir.mkdir(parents=True, exist_ok=True)

    # create a handy link to access latest log directory. Several Snakemake
    # instances may run this at the same time (multi-node runs), so the link
    # is created under a unique name and renamed over "latest" in one step
    tmp_link = logdir / f".latest.{os.getpid()}"
    tmp_link.unlink(missing_ok=True)
    tmp_link.symlink_to(config._proctime, target_is_directory=True)
    tmp_link.replace(logdir / "latest")


def write_warnings_report(logdir: str | Path) -> tuple[Path, int]:
    """Collect the warnings found in the log files of a workflow run.

    Scans all ``*.log`` files under `logdir` for lines containing the word
    "warning" (case-insensitive, also as in ``UserWarning``) and writes them to
    ``<logdir>/warnings-report.log``, grouped by log file and prefixed by their
    line number.

    Parameters
    ----------
    logdir
        log directory of the workflow run.

    Returns
    -------
    path to the report file and number of warnings found.
    """
    logdir = Path(logdir)
    report = logdir / "warnings-report.log"
    pattern = re.compile(r"warning\b", re.IGNORECASE)

    n_warnings = 0
    blocks = []
    for log_file in sorted(logdir.rglob("*.log")):
        if log_file == report:
            continue
        with log_file.open(errors="replace") as f:
            lines = [
                f"  L{i}: {line.rstrip()}"
                for i, line in enumerate(f, start=1)
                if pattern.search(line)
            ]
        if lines:
            n_warnings += len(lines)
            blocks.append("\n".join([str(log_file.relative_to(logdir)), *lines]))

    logdir.mkdir(parents=True, exist_ok=True)
    header = f"{n_warnings} warning(s) found in the log files under {logdir}"
    report.write_text("\n\n".join([header, *blocks]) + "\n")

    return report, n_warnings


def lookup_dataflow_config(l200data: Path | str) -> AttrsDict:
    """Finds and loads the dataflow configuration file.

    Parameters
    ----------
    l200data
        The path to the L200 data production cycle.

    Returns
    -------
    the dataflow configuration file as a dictionary with substitutions
    performed.

    """
    if not isinstance(l200data, Path):
        l200data = Path(l200data)

    # look for the dataflow config file
    df_cfgs = [p for p in l200data.glob("*config.*") if not p.name.startswith(".")]

    if len(df_cfgs) > 1:
        msg = f"found multiple configuration files in {l200data}, this cannot be!"
        raise RuntimeError(msg)

    if len(df_cfgs) == 0:
        msg = f"did not find any valid config file in {l200data}, this cannot be!"
        raise RuntimeError(msg)

    msg = f"found dataflow configuration file: {df_cfgs[0]}"
    log.debug(msg)

    df_cfg = AttrsDict(dbetto.utils.load_dict(df_cfgs[0]))
    df_cfg = df_cfg.setups.l200 if ("setups" in df_cfg) else df_cfg

    # substitute vars
    ldfs.subst_vars(
        df_cfg,
        var_values={"_": l200data.resolve()},
        use_env=False,
        ignore_missing=True,
    )

    # convert all strings in the "paths" block to pathlib.Path
    df_cfg["paths"] = _make_path(df_cfg.paths)

    return df_cfg


def lookup_dsp_config(l200data: str | Path) -> Path:
    """Find the ICPC DSP processing-chain configuration file in an l200data production.

    Parameters
    ----------
    l200data
        The path to the L200 data production cycle.

    Returns
    -------
    path to the single matching DSP configuration file.
    """
    if not isinstance(l200data, Path):
        l200data = Path(l200data)

    dsp_cfg_regex = r"l200-*-r%-T%-ICPC-dsp_proc_chain.*"
    dsp_cfg_files: list[Path] = []
    for sub in ("inputs/dataprod/config/tier_dsp", "inputs/dataprod/config/tier/dsp"):
        dsp_cfg_files = list((l200data / sub).glob(dsp_cfg_regex))
        if dsp_cfg_files:
            break

    if len(dsp_cfg_files) != 1:
        msg = f"could not find a suitable dsp config file in {l200data} (or multiple found)"
        raise RuntimeError(msg)

    return dsp_cfg_files[0]


def lookup_curr_mw_pars(
    l200data: str | Path | None,
    dt: float = 1.0,
    settings: Mapping | None = None,
    dsp_output: str = "curr_av",
    dt_data: float = 16.0,
) -> dict[str, int]:
    """Get the moving-window-average settings of the simulated current.

    The current waveform used for A/E (``curr_av``) is the derivative of the
    charge waveform, optionally upsampled, smoothed with
    ``dspeed.processors.moving_window_multi``. The window length, the number of
    windows and the window type are taken from the first available source:

    1. the ICPC DSP configuration of the LEGEND-200 data production `l200data`;
    2. `settings`, with keys ``length`` (in ns), ``num_mw`` and ``mw_type``;
    3. ``{"length": 48, "num_mw": 3, "mw_type": 0}``.

    Parameters
    ----------
    l200data
        path to the LEGEND-200 data production cycle, or ``None``.
    dt
        sampling period of the simulated waveforms in ns.
    settings
        moving-window-average settings, used if `l200data` is ``None``.
        Otherwise they are ignored, with a warning.
    dsp_output
        name of the DSP output holding the smoothed current.
    dt_data
        sampling period of the data waveforms before upsampling, in ns.

    Returns
    -------
    dictionary with keys ``length`` (in samples of period `dt`), ``num_mw``
    and ``mw_type``, as accepted by :func:`.psl.process_ideal_waveforms`.
    """
    if l200data is not None:
        pars = _read_curr_mw_pars(str(l200data), dsp_output, dt_data)
        if settings is not None:
            log.warning(
                "current moving-window-average settings %s are ignored, "
                "using %s from the DSP configuration of %s",
                dict(settings),
                pars,
                l200data,
            )
    elif settings is not None:
        pars = settings
    else:
        pars = {"length": 48, "num_mw": 3, "mw_type": 0}

    return {
        "length": round(float(pars["length"]) / dt),
        "num_mw": int(pars["num_mw"]),
        "mw_type": int(pars["mw_type"]),
    }


@functools.cache
def _read_curr_mw_pars(l200data: str, dsp_output: str, dt_data: float) -> dict:
    """Read the current moving-window-average settings (length in ns) from the DSP config."""
    dsp_cfg_file = lookup_dsp_config(l200data)
    processors = dbetto.utils.load_dict(dsp_cfg_file)["processors"]

    def _get_proc(name):
        for key, proc in processors.items():
            if name in (k.strip() for k in key.split(",")):
                return proc
        msg = f"DSP output '{name}' not found in {dsp_cfg_file}"
        raise KeyError(msg)

    proc = _get_proc(dsp_output)
    if proc["function"] != "moving_window_multi":
        msg = (
            f"DSP output '{dsp_output}' in {dsp_cfg_file} is computed by "
            f"'{proc['function']}', expected 'moving_window_multi'"
        )
        raise ValueError(msg)

    wf_in, length, num_mw, mw_type = proc["args"][:4]

    # the window length is in samples of the input waveform, which may be
    # upsampled with respect to the digitizer period
    period = dt_data
    proc_in = _get_proc(wf_in)
    if proc_in["function"] == "upsampler":
        period /= float(proc_in["args"][1])

    return {"length": float(length) * period, "num_mw": num_mw, "mw_type": mw_type}


def init_generated_pars_db(
    l200data: str | Path, tier: str | None = None, lazy: bool = True
) -> TextDB:
    """Initializes the pars database from a LEGEND-200 data production.

    Parameters
    ----------
    l200data
        path to LEGEND-200 data production cycle.
    tier
        pars subfolder referring to a `tier`. If None, return the full `par`
        database.
    lazy
        see :class:`~dbetto.textdb.TextDB`.

    """
    dataflow_config = lookup_dataflow_config(l200data)
    return TextDB(
        dataflow_config.paths["par" if tier is None else f"par_{tier}"], lazy=lazy
    )


def get_hit_tier_name(l200data: str) -> str:
    """Extract the name of the hit tier for this production cycle.

    If the `pht` tier is present this is used else the `hit` tier is used.

    Parameters
    ----------
    l200data
        Path to the production cycle of l200 data.

    """
    df_cfg = lookup_dataflow_config(l200data).paths

    # first check if pht exists
    has_pht = ("tier_pht" in df_cfg) and Path(df_cfg.tier_pht).exists()
    has_hit = ("tier_hit" in df_cfg) and Path(df_cfg.tier_hit).exists()

    if has_pht:
        return "pht"
    if has_hit:
        return "hit"
    msg = f"The l200data {l200data} does not contain a valid pht or hit tier"
    raise RuntimeError(msg)


def lookup_evt_files(
    l200data: str | Path, runid: str, evt_tier_name: str
) -> list[Path]:
    """Look up the `evt` tier file paths for a given run.

    Parameters
    ----------
    l200data
        Root path to the LEGEND-200 data directory.
    runid
        Run identifier string (e.g. ``"l200-p16-r008-phy"``).
    evt_tier_name
        Name of the evt tier (e.g. ``"evt"``).

    Returns
    -------
    list[Path]
        Matching evt-tier file paths for the given run.
    """
    _, period, run, data_type = re.split(r"\W+", runid)

    if isinstance(l200data, str):
        l200data = Path(l200data)

    dataflow_config = lookup_dataflow_config(l200data)

    # get the paths to evt tier files
    df_cfg = (
        dataflow_config["setups"]["l200"]["paths"]
        if ("setups" in dataflow_config)
        else dataflow_config["paths"]
    )

    evt_path = Path(df_cfg[f"tier_{evt_tier_name}"]).resolve()
    return list((evt_path / data_type / period / run).glob("*"))


def get_evt_tier_name(l200data: str) -> str:
    """Extract the name of the evt tier for this production cycle.

    If the `pet` tier is present this is used else the `evt` tier is used.

    Parameters
    ----------
    l200data
        Path to the production cycle of l200 data.

    """
    df_cfg = lookup_dataflow_config(l200data).paths

    # first check if pet exists
    has_pet = ("tier_pet" in df_cfg) and Path(df_cfg.tier_pet).exists()
    has_evt = ("tier_evt" in df_cfg) and Path(df_cfg.tier_evt).exists()

    if has_pet:
        return "pet"
    if has_evt:
        return "evt"

    msg = f"The l200data {l200data} does not contain a valid pet or evt tier"
    raise RuntimeError(msg)


def union_detector_uids(evt_files: Sequence[str | Path]) -> dict[str, int]:
    """Build the union detector name to UID mapping over a set of evt files.

    Different jobs in the same simid can produce evt files with different
    detector subsets when low-rate decays leave some detectors with zero hits.
    Their ``detector_uids`` structs then disagree on which detector names are
    present, even though the underlying name to UID mapping is consistent.
    This helper unions the entries; any genuine collision (a name mapped to
    different UIDs, or a UID mapped to different names, across files) is
    treated as a real inconsistency and raises.
    """
    union: dict[str, int] = {}
    uid_to_name: dict[int, str] = {}
    for f in evt_files:
        per_file = lh5.read("detector_uids", f)
        for name in per_file:
            uid = int(per_file[name].value)
            if name in union and union[name] != uid:
                msg = (
                    f"detector_uids inconsistency: '{name}' maps to {union[name]} "
                    f"in earlier evt files but to {uid} in {f}"
                )
                raise ValueError(msg)
            if uid in uid_to_name and uid_to_name[uid] != name:
                msg = (
                    f"detector_uids inconsistency: UID {uid} maps to "
                    f"'{uid_to_name[uid]}' in earlier evt files but to '{name}' in {f}"
                )
                raise ValueError(msg)
            union[name] = uid
            uid_to_name[uid] = name
    return union


def hash_dict(d: dict | AttrsDict) -> str:
    """Return `d` as JSON text with sorted keys, independent of the key order.

    Used in Snakemake ``params`` to track a block of settings. The text is
    readable, so Snakemake can show what changed, but it grows with `d`.
    """
    if isinstance(d, AttrsDict):
        d = d.to_dict()

    return json.dumps(d, sort_keys=True)


def string_to_remage_seed(s: str, seed: int = 0) -> int:
    """Convert a string to a positive 32-bit integer.

    This is good to use as remage seed.

    Parameters
    ----------
    s
        the string to encode.
    seed
        optional seed.

    """
    seed_bytes = seed.to_bytes(8, byteorder="big", signed=False)  # 0..2^64-1
    h = hashlib.sha256(seed_bytes + s.encode("utf-8")).digest()
    return int.from_bytes(h[:4], "big", signed=False) & 0x7FFFFFFF


def _curve_fit_popt_to_dict(popt: ArrayLike) -> dict:
    """Get the :func:`scipy.optimize.curve_fit` parameter results as a dictionary."""
    params = list(inspect.signature(current_pulse_model).parameters)
    param_names = params[1:]

    popt_dict = dict(zip(param_names, popt, strict=True))

    for key, value in popt_dict.items():
        popt_dict[key] = float(f"{value:.3g}")

    return popt_dict


def add_field_string(name: str, chunk: lgdo.Table, data: str) -> None:
    """Add a string to the output table.

    This is done in an HDF5-friendly way by storing the runid as a fixed-length
    string.
    """
    # NOTE: is this ok? will it compress well?
    dtype = h5py.string_dtype(encoding="utf-8", length=len(data))
    data_array = np.full(len(chunk), fill_value=data, dtype=dtype)
    chunk.add_field(name, lgdo.Array(data_array))


def check_nans_leq(
    array: ArrayLike,
    name: str,
    less_than_frac: float = 0.1,
    min_entries: int = 100,
) -> None:
    """Raise an exception if the fraction of NaN values in `array` is above threshold.

    Parameters
    ----------
    array
        the array to analyze.
    name
        array name for exception message.
    less_than_frac
        raise exception if fraction of NaNs is above this threshold.
    min_entries
        minimum number of entries required to apply the fraction check. With
        fewer entries, a warning is logged instead of raising an exception.

    """
    flat = ak.ravel(array)
    n_el = len(flat)
    n_nans = ak.sum(ak.is_none(ak.nan_to_none(flat)))
    if n_el < min_entries:
        if n_nans > 0:
            msg = f"{n_nans}/{n_el} NaNs in {name}, but too few entries to apply fraction check"
            log.warning(msg)
        return
    if (n_nans / n_el) > less_than_frac:
        msg = f"more than {100 * less_than_frac}% of NaNs detected in array {name}!"
        raise RuntimeError(msg)


def sorted_by(subset: Sequence, order: Sequence, block: str | None = None) -> list:
    """Sort a sequence according to a specified order, dropping duplicates.

    Parameters
    ----------
    subset
        the sequence to sort. Every item must be present in `order`.
    order
        the reference sequence defining the wanted order.
    block
        name of the configuration block `subset` comes from, used to build the
        error message if `subset` contains unknown items.

    Raises
    ------
    SimflowConfigError
        if `subset` contains items that are not in `order`.
    """
    pos = {k: i for i, k in enumerate(order)}

    unknown = [k for k in dict.fromkeys(subset) if k not in pos]
    if unknown:
        msg = f"invalid item(s) {unknown}, valid ones are {list(pos)}"
        raise SimflowConfigError(msg, block)

    # stable sort by order
    out = sorted(subset, key=pos.__getitem__)

    # deduplicate while preserving order
    seen = set()
    uniq = []
    for x in out:
        if x not in seen:
            seen.add(x)
            uniq.append(x)

    return uniq


def sanitize_dict_with_defaults(read_dict: dict, defaults: dict) -> dict:
    """Swap-in defaults when values are illegal.

    `read_dict` is left untouched: the returned dictionary owns fresh copies of
    the sub-dictionaries listed in `defaults`.
    """
    out = read_dict.copy()

    for key, sub in defaults.items():
        # copy the sub-dict: out is only a shallow copy of read_dict, so writing
        # into out[key] in place would mutate the caller's input
        out[key] = dict(out.get(key, {}))
        for field, default_val in sub.items():
            val = out[key].get(field, default_val)

            ok = isinstance(val, type(default_val))
            if isinstance(default_val, Real):
                ok = isinstance(val, Real)

            if not ok:
                msg = (
                    f"{key}.{field}={val!r} has wrong type; "
                    f"using default {default_val!r}"
                )
                log.warning(msg)
                out[key][field] = default_val
            else:
                out[key][field] = val

    return out


def get_dict_value(d: dict, field: str, default: Any | None = None) -> Any:
    """Return a value from a nested dictionary using a dot-separated field path.

    Parameters
    ----------
    d
        Dictionary to query.
    field
        Dot-separated path (e.g. ``"a.b.c"``).
    default
        Value returned if the field is not found. Defaults to ``None``.

    """
    _ptr = d
    try:
        for segment in field.split("."):
            _ptr = _ptr[segment]
    except (KeyError, TypeError):
        return default

    return _ptr
