# ruff: noqa: I002

# Copyright (C) 2025 Luigi Pertoldi <gipert@pm.me>,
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


import argparse
from collections.abc import Mapping
from functools import partial

import awkward as ak
import legenddataflowscripts as ldfs
import legenddataflowscripts.utils
import lh5
import numpy as np
import reboost
import reboost.units
from dbetto import AttrsDict
from dbetto.utils import load_dict
from lgdo import Array, Scalar, Struct, Table, VectorOfVectors
from snakemake_argparse_bridge import snakemake_compatible

from legendsimflow import nersc, spms_pars, utils, vertices
from legendsimflow.awkward import ak_by_channel, ak_isin
from legendsimflow.exceptions import SimflowConfigError
from legendsimflow.metadata import (
    encode_psd_usability,
    encode_usability,
    get_opt_light_sources,
    get_simconfig,
    get_tier_settings,
    parse_runid,
    runinfo,
)
from legendsimflow.scripts import log_script_invocation
from legendsimflow.tcm import merge_stp_n_opt_tcms_to_lh5

OFF = encode_usability("off")
ON = encode_usability("on")
VALID_PSD = encode_psd_usability("valid")


@snakemake_compatible(
    mapping={
        "stp_file": "input.stp_file",
        "opt_file": lambda snakemake: (
            snakemake.input.opt_file[0] if snakemake.input.opt_file else None
        ),
        "hit_file": lambda snakemake: (
            snakemake.input.hit_file[0] if snakemake.input.hit_file else None
        ),
        "simstat_part_file": "input.simstat_part_file",
        "usability_file": "input.usability",
        "rawid_file": "input.rawid",
        "jobid": "wildcards.jobid",
        "simid": "wildcards.simid",
        "evt_file": "output[0]",
        "log_file": "log[0]",
        "add_random_coincidences": "params.add_random_coincidences",
        "skip_opt": "params.skip_opt",
        "skip_hit": "params.skip_hit",
        "simflow_config": "config",
    }
)
def main() -> None:
    parser = argparse.ArgumentParser(description="Build the evt tier.")
    parser.add_argument("--stp-file", required=True, help="input stp tier file")
    parser.add_argument(
        "--opt-file", required=False, default=None, help="input opt tier file"
    )
    parser.add_argument(
        "--hit-file", required=False, default=None, help="input hit tier file"
    )
    parser.add_argument(
        "--simstat-part-file",
        required=True,
        help="simulation statistics partition file",
    )
    parser.add_argument(
        "--usability-file",
        required=True,
        help="detector usability YAML file",
    )
    parser.add_argument(
        "--rawid-file",
        required=True,
        help="detector rawid YAML file",
    )
    parser.add_argument("--jobid", required=True, help="job ID wildcard")
    parser.add_argument(
        "--simid",
        default=None,
        help="simulation ID wildcard, needed only in noise_trigger mode",
    )
    parser.add_argument("--evt-file", required=True, help="output evt tier file")
    parser.add_argument("--log-file", default=None, help="log file")
    parser.add_argument(
        "--add-random-coincidences",
        action="store_true",
        default=False,
        help="add random-coincidence SiPM data from real evt files",
    )
    parser.add_argument(
        "--skip-opt",
        action="store_true",
        default=False,
        help="skip the opt (SiPM) tier; no spms table will be produced",
    )
    parser.add_argument(
        "--skip-hit",
        action="store_true",
        default=False,
        help="skip the hit (HPGe) tier; no geds table will be produced",
    )
    parser.add_argument(
        "--simflow-config",
        "--config",
        dest="simflow_config",
        required=True,
        help="simflow config YAML path",
    )
    args = parser.parse_args()

    skip_opt = args.skip_opt
    skip_hit = args.skip_hit

    if skip_opt and skip_hit:
        parser.error("cannot set both --skip-opt and --skip-hit")
    if not skip_opt and args.opt_file is None:
        parser.error("--opt-file is required unless --skip-opt is set")
    if not skip_hit and args.hit_file is None:
        parser.error("--hit-file is required unless --skip-hit is set")

    config = utils.init_simflow_context(args.simflow_config, workflow=None).config

    stp_file = nersc.dvs_ro(config, args.stp_file)
    hit_file = {}
    if not skip_opt:
        hit_file["opt"] = nersc.dvs_ro(config, args.opt_file)
    if not skip_hit:
        hit_file["hit"] = nersc.dvs_ro(config, args.hit_file)
    evt_file = args.evt_file
    log_file = args.log_file
    metadata = config.metadata
    tier_evt_settings = get_tier_settings(config, "evt")
    geds_energy_thr_kev = None if skip_hit else tier_evt_settings.geds_energy_thr_kev
    geds_store_energy_thr_kev = tier_evt_settings.geds_store_energy_thr_kev
    if geds_store_energy_thr_kev is None:
        geds_store_energy_thr_kev = geds_energy_thr_kev
    elif not skip_hit and geds_store_energy_thr_kev > geds_energy_thr_kev:
        msg = (
            f"geds_store_energy_thr_kev ({geds_store_energy_thr_kev}) is above "
            f"geds_energy_thr_kev ({geds_energy_thr_kev})"
        )
        raise ValueError(msg)
    spms_energy_thr_pe = tier_evt_settings.spms_energy_thr_pe
    lar_veto_multiplicity_thr = tier_evt_settings.lar_veto_multiplicity_thr
    lar_veto_energy_sum_pe_thr = tier_evt_settings.lar_veto_energy_sum_pe_thr
    buffer_len = tier_evt_settings.buffer_len
    light_source = (
        None if args.skip_opt else get_tier_settings(config, "opt").light_source
    )
    # with tracked photons there is no expectation at unit efficiency
    store_expected_pes = (
        light_source == "optmap" and get_tier_settings(config, "opt").store_expected_pes
    )
    simstat_part_file = nersc.dvs_ro(config, args.simstat_part_file)
    add_random_coincidences = args.add_random_coincidences
    l200data = config.paths.get("l200data", None)
    usability_map = AttrsDict(load_dict(nersc.dvs_ro(config, args.usability_file)))
    rawid_map = AttrsDict(load_dict(nersc.dvs_ro(config, args.rawid_file)))

    # get the psd settings
    tier_hit_settings = get_tier_settings(config, "hit")
    simulate_psd = tier_hit_settings.simulate_psd
    simulate_psd_with_psl = tier_hit_settings.simulate_psd_with_psl
    store_surface_steps = not skip_hit and tier_hit_settings.store_surface_steps

    evt_file, move2cfs = nersc.make_on_scratch(config, evt_file)

    # setup logging
    log = ldfs.utils.build_log(metadata.simprod.config.logging.to_dict(), log_file)
    log_script_invocation(log, "tier-evt", parser, args)
    perf_block, print_stats, print_stats_since_last = reboost.make_profiler()

    log.info("merging hit and opt TCMs")
    with perf_block("merge_tcms()"):
        if skip_opt or light_source == "tracked_photons":
            # without SiPM data, or with tracked photons (the stp TCM already
            # lists the SiPM rows), stream the stp TCM directly into the evt file
            wo = "write_safe"
            for chunk in lh5.LH5Iterator(str(stp_file), "tcm", buffer_len=buffer_len):
                lh5.write(chunk, "tcm", str(evt_file), wo_mode=wo)
                wo = "append"
        else:
            # the opt tier pools the light of all scintillator hits of a TCM row
            stp_uids = reboost.get_remage_detector_uids(stp_file)
            table2uid = {name: uid for uid, name in stp_uids.items()}
            # a source without energy depositions in this job has no table, and
            # so no UID in the TCM
            tables = [
                s.table
                for s in get_opt_light_sources(
                    config, get_tier_settings(config, "opt").optmap_per_sipm
                ).values()
            ]
            scintillator_uids = [table2uid[t] for t in tables if t in table2uid]
            if not scintillator_uids:
                msg = (
                    f"none of the scintillator tables {tables} found in "
                    f"{stp_file}. tables in the file: {sorted(table2uid)}"
                )
                raise SimflowConfigError(
                    msg, f"simprod.config.tier.opt.{config.experiment}.settings"
                )

            merge_stp_n_opt_tcms_to_lh5(
                stp_file,
                hit_file["opt"],
                evt_file,
                scintillator_uids=scintillator_uids,
                buffer_len=buffer_len,
            )

    # test that the evt tcm has the same amount of rows as the stp tcm
    if lh5.read_n_rows("tcm", stp_file) != lh5.read_n_rows("tcm", evt_file):
        msg = (
            "stp and evt tcm should have same number of rows not "
            f"stp={lh5.read_n_rows('tcm', stp_file)}, "
            f"evt={lh5.read_n_rows('tcm', evt_file)}"
        )
        if not skip_hit:
            msg += f", hit={lh5.read_n_rows('tcm', hit_file['hit'])}"
        if not skip_opt:
            msg += f", opt={lh5.read_n_rows('tcm', hit_file['opt'])}"
        raise ValueError(msg)

    # get the mapping of detector name to UID
    # NOTE: we check on disk because we are not sure which tables were processed in
    # the hit tiers
    det2uid = {}
    uid2det = {}
    for tier in ("opt", "hit"):
        if (tier == "opt" and skip_opt) or (tier == "hit" and skip_hit):
            det2uid[tier] = {}
            uid2det[tier] = {}
            continue
        uid2det[tier] = reboost.get_remage_detector_uids(
            hit_file[tier], lh5_table="hit"
        )
        det2uid[tier] = {name: uid for uid, name in uid2det[tier].items()}
        msg = f"found mapping name -> uid ({tier} tier): {det2uid[tier]}"
        log.debug(msg)

    # little helper to simplify the code below
    def _read_hits(tcm_ak, tier, field):
        if not uid2det[tier]:
            return ak.Array([[] for _ in range(len(ak.num(tcm_ak[tier].row_in_table)))])

        msg = f"loading {field=} data from {tier=} (file {hit_file[tier]})"
        log.debug(msg)

        with perf_block("_read_hits()"):
            return reboost.read_hit_field_by_tcm(
                tcm_ak[tier],
                hit_file[tier],
                field,
                uid2det[tier],
                with_units=True,
            )

    if (
        add_random_coincidences
        and tier_evt_settings.random_coincidence_mode == "noise_trigger"
        and args.simid is None
    ):
        msg = (
            "--simid is required in noise_trigger mode: the noise-trigger file is "
            "selected by the SIS position declared in the simid's geometry config"
        )
        raise ValueError(msg)

    # SIS number and position necessary in noise_trigger mode for noise trigger file selection
    sis_cfg = (
        get_simconfig(config, "stp").get(args.simid, {}).get("geom_config_extra", {})
    ).get("sis", {})
    sis_and_position = [
        (n, c["sis_z"]) for n, c in sis_cfg.items() if c and "sis_z" in c
    ]

    partitions = load_dict(simstat_part_file)[f"job_{args.jobid}"]

    # the primary vertex of each simulated event, if stored in the stp file
    with perf_block("read_primaries()"):
        primaries = vertices.read_primaries(stp_file)
    if primaries is None:
        log.info("no primary vertex information in the stp file")
    else:
        msg = f"adding primary vertex fields: {primaries.fields[1:]}"
        log.info(msg)
        stp_uids = reboost.get_remage_detector_uids(stp_file)

    # use write_safe on the first chunk to catch stale data from a failed retry
    evt_wo_mode = "write_safe"

    log.info("begin iterating over TCM")
    for runid_idx, (runid, evt_idx_range) in enumerate(partitions.items()):
        msg = (
            f"processing partition corresponding to {runid} "
            f"[{runid_idx + 1}/{len(partitions)}], event range {evt_idx_range}"
        )
        log.info(msg)

        evt_start, evt_end = evt_idx_range
        # evt_idx_range is [start, end] inclusive
        n_entries = evt_end - evt_start + 1

        # canonical non-OFF SiPM channel UIDs for this run, in ascending order.
        # used to pad events with no edep in LAr photons
        on_spms_uids = (
            sorted(
                uid
                for det_name, uid in det2uid["opt"].items()
                if usability_map[runid].get(det_name, "on") != "off"
            )
            if not skip_opt
            else []
        )

        if add_random_coincidences:
            with perf_block("lookup_l200data_evts_for_rc()"):
                evt_tier_name = utils.get_evt_tier_name(l200data)
                rc_runid = tier_evt_settings.random_coincidence_runid
                if isinstance(rc_runid, Mapping):
                    if runid not in rc_runid:
                        msg = (
                            f"no random_coincidence_runid entry for {runid} in the "
                            "evt tier settings"
                        )
                        raise KeyError(msg)
                    rc_runid = rc_runid[runid]
                rc_mode = tier_evt_settings.random_coincidence_mode
                msg = (
                    f"looking up {rc_mode} files for random coincidences "
                    f"from {rc_runid or runid}"
                )
                log.debug(msg)
                rc_evt_files = sorted(
                    utils.lookup_evt_files(l200data, rc_runid or runid, evt_tier_name)
                )
                if not rc_evt_files:
                    msg = "no RC evt files found for random coincidences"
                    raise RuntimeError(msg)

                # a noise-trigger run visits several SIS positions and writes one
                # file per position
                if rc_mode == "noise_trigger" and len(sis_and_position) == 1:
                    rc_evt_files = spms_pars.select_sis_position_file(
                        rc_evt_files,
                        runinfo(metadata, rc_runid or runid),
                        *sis_and_position[0],
                    )

                rc_index_lookup = spms_pars.build_rc_evt_index_lookup(
                    rc_evt_files, mode=rc_mode
                )

            # the RC channels carry the rawids of the run they are drawn
            # from: map them to the simulation UIDs through the channel names
            rc_uid_of_rawid = {
                rawid: det2uid["opt"][name]
                for name, rawid in rawid_map[rc_runid or runid].items()
                if name in det2uid["opt"]
            }
            # state is reset per partition so RC events are drawn independently
            # for each run slice
            rc_file_state: dict = {}

        # iterate over the unified tcm for this partition; an empty partition
        # (n_entries=0) produces no chunks and is silently skipped
        # NOTE: open mode is append because we will write to the same file
        it = lh5.LH5Iterator(
            str(evt_file),
            "tcm",
            i_start=evt_start,
            n_entries=n_entries,
            buffer_len=buffer_len,
            h5py_open_mode="a",
        )
        # buffer_len in memory units counts only the TCM, but every event gets
        # the full SiPM fields: events with few TCM entries (e.g. in bulk HPGe
        # simulations) would otherwise make very large chunks
        it.buffer_len = min(it.buffer_len, tier_evt_settings.max_events_per_chunk)
        # the evt TCM has the same rows as the stp TCM, in the same order
        stp_tcm_row = evt_start
        for chunk in it:
            unified_tcm = chunk.view_as("ak")
            out_table = Table(size=len(unified_tcm))

            # split the unified TCM in two, one for each tier. in this way we will be
            # able to read data from each tier
            tcm = {}
            for tier in ("opt", "hit"):
                mask = ak_isin(unified_tcm.table_key, det2uid[tier].values())
                tcm[tier] = unified_tcm[mask]

            # trigger table
            # -------------
            out_table.add_field("trigger", Table(size=len(unified_tcm)))

            # global fields that are constant over the full events
            # take them from the hit tier if available, otherwise from opt
            trigger_source = "opt" if skip_hit else "hit"
            for constant_field in ["run", "period", "evtid"]:
                if skip_hit and constant_field in ("run", "period"):
                    # opt TCM can be empty for events with no LAr deposit — reading
                    # from opt would give NaN. Source run/period from the partition
                    # runid instead, where they are always known.
                    _, _period, _run, _ = parse_runid(runid)
                    val = _period if constant_field == "period" else _run
                    out_table.add_field(
                        f"trigger/{constant_field}",
                        Array(np.full(len(unified_tcm), val, dtype=np.float64)),
                    )
                    continue

                data = _read_hits(tcm, trigger_source, constant_field)

                # sanity check
                assert len(data) == len(tcm[trigger_source])

                # replace the awkward missing values with NaN for LH5 compatibility
                data = ak.fill_none(ak.firsts(data, axis=-1), np.nan)
                out_table.add_field(f"trigger/{constant_field}", Array(data))

            timestamp = _read_hits(tcm, trigger_source, "t0")
            timestamp = ak.fill_none(ak.firsts(timestamp, axis=-1), np.nan)
            out_table.add_field(
                "trigger/timestamp",
                # float64: time since the primary decay, can be hours
                Array(np.asarray(timestamp, dtype=np.float64), attrs={"units": "ns"}),
            )

            # HPGe table
            # ----------
            if not skip_hit:
                out_table.add_field("geds", Table(size=len(unified_tcm)))

                # first read usability and energy
                usability = _read_hits(tcm, "hit", "usability")
                psd_usability = _read_hits(tcm, "hit", "psd_usability")
                energy = _read_hits(tcm, "hit", "energy")

                # store the hits of ON and AC detectors above the storage threshold.
                # The per-event fields count only the hits above the analysis
                # threshold, as in the LEGEND-200 data
                hitsel = (usability != OFF) & (energy > geds_store_energy_thr_kev)
                above_thr = hitsel & (energy > geds_energy_thr_kev)

                # we want to still be able to know which detectors are ON (and not AC)
                out_table.add_field("geds/quality", Table(size=len(unified_tcm)))
                out_table.add_field(
                    "geds/quality/is_good_channel",
                    VectorOfVectors(usability[hitsel] == ON),
                )
                out_table.add_field(
                    "geds/energy",
                    VectorOfVectors(
                        ak.values_astype(energy[hitsel], np.float32),
                        attrs={"units": "keV"},
                    ),
                )
                # NOTE: the energy sum does not include AC detectors
                out_table.add_field(
                    "geds/energy_sum",
                    Array(
                        np.asarray(
                            ak.sum(energy[above_thr & (usability == ON)], axis=-1),
                            dtype=np.float32,
                        ),
                        attrs={"units": "keV"},
                    ),
                )

                # fields to identify detectors and lookup stuff in the lower tiers
                out_table.add_field(
                    "geds/rawid", VectorOfVectors(tcm["hit"].table_key[hitsel])
                )
                out_table.add_field(
                    "geds/hit_idx", VectorOfVectors(tcm["hit"].row_in_table[hitsel])
                )

                # PSD subtable: common flags live directly under psd, while
                # method-specific fields go into dedicated subtables
                if simulate_psd or simulate_psd_with_psl:
                    out_table.add_field("geds/psd", Table(size=len(unified_tcm)))
                    out_table.add_field(
                        "geds/psd/is_good",
                        VectorOfVectors(psd_usability[hitsel] == VALID_PSD),
                    )

                # single-template A/E PSD
                if simulate_psd:
                    out_table.add_field(
                        "geds/psd/single_temp", Table(size=len(unified_tcm))
                    )

                    aoe = _read_hits(tcm, "hit", "psd/single_temp/aoe")
                    out_table.add_field(
                        "geds/psd/single_temp/aoe",
                        VectorOfVectors(ak.values_astype(aoe[hitsel], np.float32)),
                    )
                    drift_time = _read_hits(
                        tcm, "hit", "psd/single_temp/drift_time_amax"
                    )
                    out_table.add_field(
                        "geds/psd/single_temp/drift_time_amax",
                        VectorOfVectors(
                            ak.values_astype(drift_time[hitsel], np.float32)
                        ),
                    )
                    aoe_corr = _read_hits(tcm, "hit", "psd/single_temp/aoe_corr")
                    out_table.add_field(
                        "geds/psd/single_temp/aoe_corr",
                        VectorOfVectors(ak.values_astype(aoe_corr[hitsel], np.float32)),
                    )
                    out_table.add_field(
                        "geds/psd/single_temp/has_aoe",
                        VectorOfVectors(~np.isnan(aoe[hitsel])),
                    )

                    is_ss = _read_hits(tcm, "hit", "psd/single_temp/is_single_site")
                    out_table.add_field(
                        "geds/psd/single_temp/is_single_site",
                        VectorOfVectors(is_ss[hitsel]),
                    )

                # pulse-shape-library (PSL) based PSD
                if simulate_psd_with_psl:
                    out_table.add_field(
                        "geds/psd/pulse_lib", Table(size=len(unified_tcm))
                    )

                    aoe_corr = _read_hits(tcm, "hit", "psd/pulse_lib/aoe_corr")
                    out_table.add_field(
                        "geds/psd/pulse_lib/aoe_corr",
                        VectorOfVectors(ak.values_astype(aoe_corr[hitsel], np.float32)),
                    )

                    aoe = _read_hits(tcm, "hit", "psd/pulse_lib/aoe")

                    out_table.add_field(
                        "geds/psd/pulse_lib/aoe",
                        VectorOfVectors(ak.values_astype(aoe[hitsel], np.float32)),
                    )
                    out_table.add_field(
                        "geds/psd/pulse_lib/has_aoe",
                        VectorOfVectors(~np.isnan(aoe[hitsel])),
                    )
                    drift_time = _read_hits(tcm, "hit", "psd/pulse_lib/drift_time_amax")
                    out_table.add_field(
                        "geds/psd/pulse_lib/drift_time_amax",
                        VectorOfVectors(
                            ak.values_astype(drift_time[hitsel], np.float32)
                        ),
                    )
                    is_ss = _read_hits(tcm, "hit", "psd/pulse_lib/is_single_site")
                    out_table.add_field(
                        "geds/psd/pulse_lib/is_single_site",
                        VectorOfVectors(is_ss[hitsel]),
                    )
                    is_bb_like = _read_hits(tcm, "hit", "psd/pulse_lib/is_bb_like")
                    out_table.add_field(
                        "geds/psd/pulse_lib/is_bb_like",
                        VectorOfVectors(is_bb_like[hitsel]),
                    )
                    is_high_aoe = _read_hits(tcm, "hit", "psd/pulse_lib/is_high_aoe")
                    out_table.add_field(
                        "geds/psd/pulse_lib/is_high_aoe",
                        VectorOfVectors(is_high_aoe[hitsel]),
                    )
                # energy depositions near the n+ surface, one list per hit
                if store_surface_steps:
                    out_table.add_field("geds/surface", Table(size=len(unified_tcm)))
                    for field, units in (
                        ("edep", "keV"),
                        ("distance_to_nplus", "mm"),
                        ("energy_bulk", "keV"),
                    ):
                        data = reboost.units.units_conv_ak(
                            _read_hits(tcm, "hit", f"surface/{field}"), units
                        )
                        if field != "energy_bulk" and data.ndim == 2:
                            # no hits in this chunk: the empty hit lists still
                            # need the type of step lists to append to the file
                            data = ak.unflatten(
                                ak.unflatten(
                                    np.zeros(0, np.float32), np.zeros(0, np.int64)
                                ),
                                ak.num(data),
                            )
                        out_table.add_field(
                            f"geds/surface/{field}",
                            VectorOfVectors(
                                ak.values_astype(data[hitsel], np.float32),
                                attrs={"units": units},
                            ),
                        )

                # compute multiplicity
                geds_multiplicity = ak.sum(above_thr, axis=-1)
                out_table.add_field("geds/multiplicity", Array(geds_multiplicity))
            else:
                geds_multiplicity = ak.Array(np.zeros(len(unified_tcm), dtype=np.int64))

            # SiPM table
            # ----------
            if not skip_opt:
                out_table.add_field("spms", Table(size=len(unified_tcm)))

                # as in data, every event lists all channels that are not OFF,
                # also those without light. hits of OFF channels are dropped, in
                # line with the evt tier in pygama. with tracked photons an event
                # holds only the SiPMs that saw light, and a SiPM can have more
                # than one hit
                n_events = len(unified_tcm)
                by_channel = partial(
                    ak_by_channel,
                    uids=tcm["opt"].table_key,
                    channels=on_spms_uids,
                )
                out_table.add_field(
                    "spms/rawid", VectorOfVectors(ak.Array([on_spms_uids] * n_events))
                )

                energy = _read_hits(tcm, "opt", "energy")
                # we also discard all pulses with amplitude below threshold
                pesel = energy > spms_energy_thr_pe
                energy_sel = by_channel(energy[pesel])
                out_table.add_field(
                    "spms/energy",
                    VectorOfVectors(ak.values_astype(energy_sel, np.float32)),
                )

                is_saturated = by_channel(
                    _read_hits(tcm, "opt", "is_saturated"), reduce=ak.any
                )
                out_table.add_field("spms/is_saturated", VectorOfVectors(is_saturated))

                if store_expected_pes:
                    expected_pes = by_channel(
                        _read_hits(tcm, "opt", "expected_pes"), reduce=ak.sum
                    )
                    out_table.add_field(
                        "spms/expected_pes",
                        VectorOfVectors(ak.values_astype(expected_pes, np.float32)),
                    )

                # -1 for channels without a hit
                hit_idx = by_channel(
                    tcm["opt"].row_in_table,
                    reduce=lambda a, axis: ak.fill_none(ak.firsts(a, axis=axis), -1),
                )
                out_table.add_field("spms/hit_idx", VectorOfVectors(hit_idx))

                # relative to the trigger, t0 difference taken in float64
                dt = _read_hits(tcm, "opt", "dt")
                hit_t0 = _read_hits(tcm, "opt", "t0")
                time = dt + (hit_t0 - timestamp)
                time_sel = by_channel(time[pesel])
                out_table.add_field(
                    "spms/time",
                    VectorOfVectors(
                        ak.values_astype(time_sel, np.float32), attrs={"units": "ns"}
                    ),
                )

                if add_random_coincidences:
                    with perf_block("get_chunk_rc_data()"):
                        rc_chunk = spms_pars.get_chunk_rc_data(
                            [str(f) for f in rc_evt_files],
                            rc_file_state,
                            len(unified_tcm),
                            rc_index_lookup,
                        )
                    msg = (
                        f"matching RC channels of {rc_runid or runid} to the "
                        f"non-OFF SiPM channels of {runid} by name"
                    )
                    log.debug(msg)
                    rc_chunk = spms_pars.reorder_rc_channels(
                        rc_chunk, rc_uid_of_rawid, on_spms_uids
                    )

                    out_table.add_field(
                        "spms/rc_energy",
                        VectorOfVectors(ak.values_astype(rc_chunk.npe, np.float32)),
                    )
                    out_table.add_field(
                        "spms/rc_time",
                        VectorOfVectors(
                            ak.values_astype(rc_chunk.t0, np.float32),
                            attrs={"units": "ns"},
                        ),
                    )

                # derived observables use simulated and random-coincidence pulses
                energy_all = energy_sel
                if add_random_coincidences:
                    energy_all = ak.concatenate([energy_sel, rc_chunk.npe], axis=-1)

                # total amount of light per event
                energy_sum = ak.sum(ak.sum(energy_all, axis=-1), axis=-1)
                out_table.add_field(
                    "spms/energy_sum",
                    Array(np.asarray(energy_sum, dtype=np.float32)),
                )

                # how many channels saw some light
                spms_multiplicity = ak.sum(ak.num(energy_all, axis=-1) > 0, axis=-1)
                out_table.add_field("spms/multiplicity", Array(spms_multiplicity))
            else:
                energy_sum = ak.Array(np.zeros(len(unified_tcm), dtype=np.float32))
                spms_multiplicity = ak.Array(np.zeros(len(unified_tcm), dtype=np.int64))

            # coincidences table
            # ------------------
            out_table.add_field("coincident", Table(size=len(unified_tcm)))

            # is there a signal in the HPGe array?
            if not skip_hit:
                out_table.add_field("coincident/geds", Array(geds_multiplicity > 0))

            # is there a signal in the LAr instrumentation?
            if not skip_opt:
                lar_veto = (spms_multiplicity >= lar_veto_multiplicity_thr) | (
                    energy_sum >= lar_veto_energy_sum_pe_thr
                )
                out_table.add_field("coincident/spms", Array(lar_veto))

            # primary vertex table
            # --------------------
            if primaries is not None:
                out_table.add_field("vtx", Table(size=len(unified_tcm)))

                with perf_block("match_primaries()"):
                    evtid = vertices.read_evtid_by_tcm(
                        stp_file, stp_uids, stp_tcm_row, len(unified_tcm)
                    )
                    prim = vertices.match_primaries(primaries, evtid)

                for field, units in (
                    ("xloc", "mm"),
                    ("yloc", "mm"),
                    ("zloc", "mm"),
                    ("time", "ns"),
                ):
                    if field in prim.fields:
                        out_table.add_field(
                            f"vtx/{field}",
                            Array(prim[field].to_numpy(), attrs={"units": units}),
                        )
                if "energy" in prim.fields:
                    out_table.add_field(
                        "vtx/energy",
                        VectorOfVectors(prim.energy, attrs={"units": "keV"}),
                    )

            stp_tcm_row += len(unified_tcm)

            # now write down
            with perf_block("write_chunk()"):
                lh5.write(out_table, "evt", evt_file, wo_mode=evt_wo_mode)
                evt_wo_mode = "append"

        print_stats_since_last()

    # always written (empty when both skip_hit and skip_opt) so cvt can rely on
    # a stable schema. Reboost UIDs are disjoint between systems so the union
    # is unambiguous.
    detector_uids = Struct(
        {
            name: Scalar(int(uid))
            for tier in ("hit", "opt")
            for name, uid in det2uid[tier].items()
        }
    )
    lh5.write(detector_uids, "detector_uids", evt_file, wo_mode="append")

    # forward the number of simulated primary events that remage stores at the
    # root of the stp file, so it can be summed across jobs at the cvt tier and
    # used to normalise the pdf histograms.
    lh5.write(
        lh5.read("number_of_simulated_events", stp_file),
        "number_of_simulated_events",
        evt_file,
        wo_mode="append",
    )

    with perf_block("move_to_cfs()"):
        move2cfs()

    print_stats()


if __name__ == "__main__":
    main()
