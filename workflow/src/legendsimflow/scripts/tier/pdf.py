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
import copy
import itertools
from collections.abc import Iterable
from pathlib import Path

import awkward as ak
import legenddataflowscripts as ldfs
import legenddataflowscripts.utils
import lh5
import numpy as np
from dbetto.utils import load_dict
from lgdo import Struct
from snakemake_argparse_bridge import snakemake_compatible

from legendsimflow import nersc, patterns, utils
from legendsimflow.exceptions import SimflowConfigError
from legendsimflow.metadata import (
    get_sanitized_fccd_uncertainty,
    get_tier_settings,
    runinfo,
)
from legendsimflow.partitioning import (
    evt_files_by_job,
    primaries_per_run,
    runid_by_period_and_run,
)
from legendsimflow.pdf import (
    build_pdf_grid,
    collected_energy,
    fccd_layer_energy,
    fill_evt_histograms,
    fill_histograms,
    flatten_surface_steps,
    format_pdf_struct,
    grid_axis_values,
    group_detectors,
    mul1_hits,
    new_histograms,
    write_pdf_file,
)
from legendsimflow.scripts import log_script_invocation
from legendsimflow.selections import (
    aoe_categories,
    aoe_model,
    category_levels,
    evt_fields,
    fccd_by_uid,
    is_spms_coincident,
    lar_categories,
)


def _aoe_flags_per_hit(
    psd: ak.Array, model: str
) -> tuple[np.ndarray, np.ndarray, np.ndarray | None]:
    """Return the A/E flags of :func:`.selections.aoe_flags` for every simulated HPGe hit."""

    def flat(field):
        return ak.to_numpy(ak.flatten(field))

    aoe = psd[model]
    high = flat(aoe.is_high_aoe) if model == "pulse_lib" else None
    return flat(psd.is_good & aoe.has_aoe), flat(aoe.is_single_site), high


@snakemake_compatible(
    mapping={
        "evt_files": "input.evt_files",
        "simstat_part_file": "input.simstat_part_file",
        "runlist": "params.runlist",
        "hpge_detectors": "params.hpge_detectors",
        "pdf_file": "output.pdf_file",
        "run_dir": "output.run_dir",
        "log_file": "log[0]",
        "simid": "wildcards.simid",
        "simflow_config": "config",
    }
)
def main() -> None:
    parser = argparse.ArgumentParser(
        description="Build the pdf tier files of the runs of a simulation, and their sum."
    )
    parser.add_argument(
        "--evt-files", nargs="+", required=True, help="evt tier files of the simulation"
    )
    parser.add_argument(
        "--simstat-part-file",
        required=True,
        help="simulation statistics partition file of the simulation",
    )
    parser.add_argument(
        "--runlist", nargs="+", required=True, help="runs of the simulation"
    )
    parser.add_argument(
        "--pdf-file", required=True, help="output pdf tier file, summed over the runs"
    )
    parser.add_argument(
        "--run-dir",
        default=None,
        help="output folder of the pdf tier files of the runs, none if not given",
    )
    parser.add_argument(
        "--hpge-detectors",
        nargs="*",
        default=[],
        help="names of the HPGe detectors with a detector group of their own",
    )
    parser.add_argument("--simid", required=True, help="simulation ID wildcard")
    parser.add_argument("--log-file", default=None, help="log file")
    parser.add_argument(
        "--simflow-config",
        "--config",
        dest="simflow_config",
        required=True,
        help="simflow config YAML path",
    )
    args = parser.parse_args()

    config = utils.init_simflow_context(args.simflow_config, workflow=None).config

    tier_pdf_settings = get_tier_settings(config, "pdf")
    tier_evt_settings = get_tier_settings(config, "evt")
    tier_hit_settings = get_tier_settings(config, "hit")

    log = ldfs.utils.build_log(
        config.metadata.simprod.config.logging.to_dict(), args.log_file
    )
    log_script_invocation(log, "tier-pdf", parser, args)

    # 1. the partition file tells which runs have events in which job: needed
    # to assign each event to its run
    partitions = load_dict(nersc.dvs_ro(config, args.simstat_part_file))
    runlist = sorted(set(args.runlist))
    if extra := {r for part in partitions.values() for r in part} - set(runlist):
        msg = f"runs {sorted(extra)} of the partition file are not in the run list"
        raise SimflowConfigError(msg)

    # the evt tier stores only the period and run of each event
    runid_of = runid_by_period_and_run(runlist)

    # the last job holding events of each run: its file is written after it
    last_job = {}
    for job in sorted(partitions):
        for runid in partitions[job]:
            last_job[runid] = job

    evt_files = evt_files_by_job(nersc.dvs_ro(config, list(args.evt_files)), partitions)

    # 2. a pdf is normalised by its number of simulated primaries: share the
    # primaries of the simulation among the runs.
    # the number of simulated primaries of each job is written by remage at
    # the root of its stp file and forwarded by the evt tier
    n_primaries = sum(
        int(lh5.read("number_of_simulated_events", f).value) for f in evt_files.values()
    )
    livetimes = {r: runinfo(config.metadata, r).livetime_in_s for r in runlist}
    primaries = primaries_per_run(livetimes, n_primaries)
    log.info(
        "... %s simulated events shared among the runs: %s", n_primaries, primaries
    )

    # 3. a pdf file per run (only with --run-dir) allows comparing with the
    # data of single runs; their sum is the pdf of the simulation
    runwise = args.run_dir is not None
    if runwise:
        run_dir = Path(args.run_dir)
        run_dir.mkdir(parents=True, exist_ok=True)

    def run_file(runid: str) -> Path:
        name = patterns.output_tier_pdf_run_filename(
            config, simid=args.simid, runid=runid
        ).name
        return run_dir / name

    # without HPGe data (skip_hit) there is nothing to histogram: the files
    # hold only the number of primaries
    if tier_evt_settings.skip_hit:
        if runwise:
            for runid in runlist:
                write_pdf_file(
                    run_file(runid), Struct(), nr_sim_events=primaries[runid]
                )
        write_pdf_file(args.pdf_file, Struct(), nr_sim_events=n_primaries)
        return

    # 4. the events are split into categories (LAr veto, A/E, FCCD) and
    # detector groups, one histogram each: set up the cuts that define them
    has_spms_coinc = not tier_evt_settings.skip_opt
    model = aoe_model(tier_hit_settings)
    fccd_thr = tier_pdf_settings.fccd_tag_energy_thr_kev
    if fccd_thr is not None and not tier_hit_settings.store_surface_steps:
        msg = (
            "fccd_tag_energy_thr_kev needs the steps near the n+ surface, "
            "run the hit tier with store_surface_steps"
        )
        raise ValueError(msg)
    morph = tier_pdf_settings.morph_dead_layer
    if morph and not tier_hit_settings.store_surface_steps:
        msg = (
            "morph_dead_layer needs the steps near the n+ surface, "
            "run the hit tier with store_surface_steps"
        )
        raise ValueError(msg)

    # name to UID map written at evt-tier build time
    name_to_uid = utils.union_detector_uids(list(evt_files.values()))
    group_uids = group_detectors(
        tier_pdf_settings.detector_groups, name_to_uid, args.hpge_detectors
    )
    levels = category_levels(has_spms_coinc, model, fccd_thr)
    # the thresholds of the cuts, as arguments of fill_evt_histograms
    selection = {
        "energy_thr_kev": tier_evt_settings.geds_energy_thr_kev,
        "aoe_model": model,
    }
    if has_spms_coinc:
        selection["lar_veto"] = (
            tier_evt_settings.lar_veto_multiplicity_thr,
            tier_evt_settings.lar_veto_energy_sum_pe_thr,
        )
    if fccd_thr is not None or morph:
        sorted_uids, fccd_mm = fccd_by_uid(
            config.metadata, name_to_uid, tier_hit_settings.surface_depth_in_mm
        )
    if fccd_thr is not None:
        selection["fccd"] = (fccd_thr, sorted_uids, fccd_mm)

    # read only the columns the cuts need: the others are large
    fields = evt_fields(has_spms_coinc, model, fccd_thr is not None or morph)
    if morph:
        fields.append("geds/surface/energy_bulk")

    # 5. with files per run, fill one set of histograms per run. When a run is
    # complete, write its file and add it to the sum, to keep few runs in
    # memory. Without, all runs fill the histograms of the sum directly
    open_runs = {}
    done = set()
    sum_histograms, sum_mul2_hist = new_histograms(levels, group_uids)

    # multiplicity-1 histograms at each point of the grid of dead-layer
    # models, summed over the runs: the FCCD is shifted by fccd_sigma times
    # its (negative or positive) uncertainty, limited to the physical range
    if morph:
        thr = tier_evt_settings.geds_energy_thr_kev
        uid_to_name = {uid: n for n, uid in name_to_uid.items()}
        fccd_unc_mm = np.array(
            [
                get_sanitized_fccd_uncertainty(config.metadata, uid_to_name[u])
                for u in sorted_uids
            ]
        )
        morph_axes = {
            name: tuple(tier_pdf_settings.morph_grid[name])
            for name in ("fccd_sigma", "dlf")
        }
        morph_fccd_range = (
            tier_pdf_settings.morph_min_fccd_in_mm,
            tier_hit_settings.surface_depth_in_mm,
        )
        morph_points = {}
        for sigma, dlf in itertools.product(
            *(grid_axis_values(*axis) for axis in morph_axes.values())
        ):
            unc = fccd_unc_mm[:, 1] if sigma >= 0 else fccd_unc_mm[:, 0]
            morph_points[(float(sigma), float(dlf))] = (
                np.clip(fccd_mm + sigma * unc, *morph_fccd_range),
                copy.deepcopy(sum_histograms),
            )
        log.info("... building the PDFs at %d dead-layer models", len(morph_points))

    def close(runids: Iterable[str]) -> None:
        nonlocal sum_mul2_hist
        for runid in runids:
            done.add(runid)
            run_histograms = open_runs.pop(runid, None)
            if not runwise:
                continue
            # a run without events gets empty histograms
            histograms, mul2_hist = run_histograms or new_histograms(levels, group_uids)
            log.info("... writing %s", run_file(runid))
            write_pdf_file(
                run_file(runid),
                format_pdf_struct(histograms, levels, mul2_hist),
                nr_sim_events=primaries[runid],
            )
            for combo, per_group in histograms.items():
                for group, h in per_group.items():
                    sum_histograms[combo][group] += h
            sum_mul2_hist += mul2_hist

    # the evt tier writes the events of each job run by run, in the order
    # of the runs, and a run spans consecutive jobs. A run is complete when
    # a later run starts in its last job
    for job in sorted(evt_files):
        log.info("... reading %s", evt_files[job])
        for chunk in lh5.LH5Iterator(
            evt_files[job],
            "evt",
            field_mask=fields,
            buffer_len=tier_pdf_settings.buffer_len,
        ):
            data = chunk.view_as("ak")
            # the evt tier takes the period and run from the hit tier: they
            # are NaN for events without HPGe hits, which fill no histogram
            data = data[~np.isnan(data.trigger.run)]
            period = ak.to_numpy(data.trigger.period).astype(int)
            run = ak.to_numpy(data.trigger.run).astype(int)
            runids = {}
            for p, r in set(zip(period, run, strict=True)):
                runid = runid_of.get((p, r))
                if runid not in partitions[job] or runid in done:
                    msg = (
                        f"{evt_files[job]} has events of period {p} run {r}, "
                        "not in the partition file or not in the order of the runs"
                    )
                    raise RuntimeError(msg)
                runids[runid] = (period == p) & (run == r)

            if not runids:
                continue
            # a later run has started: the earlier ones ending in this job are
            # complete. Close them before the next histograms are made (the 2D
            # multiplicity-2 histogram alone is 288 MB)
            last = max(runids)
            close([r for r in open_runs if r < min(runids) and last_job[r] == job])
            for runid in sorted(runids):
                if runid not in open_runs:
                    open_runs[runid] = (
                        new_histograms(levels, group_uids)
                        if runwise
                        else (sum_histograms, sum_mul2_hist)
                    )
                fill_evt_histograms(
                    *open_runs[runid], data[runids[runid]], group_uids, **selection
                )
                if runid < last and last_job[runid] == job:
                    close([runid])

            if morph:
                # one entry per hit: the threshold, the multiplicity and the
                # FCCD tag change with the dead-layer model, the LAr and A/E
                # categories do not
                geds = data.geds
                hit_evt = np.repeat(
                    np.arange(len(data)), ak.to_numpy(ak.num(geds.energy))
                )
                energy_hit = ak.to_numpy(ak.flatten(geds.energy))
                uid_hit = ak.to_numpy(ak.flatten(geds.rawid))
                is_good = ak.to_numpy(ak.flatten(geds.quality.is_good_channel))
                in_category_hit = {}
                if has_spms_coinc:
                    lar = lar_categories(
                        is_spms_coincident(data, *selection["lar_veto"])
                    )
                    in_category_hit |= {k: v[hit_evt] for k, v in lar.items()}
                if model is not None:
                    in_category_hit |= aoe_categories(
                        *_aoe_flags_per_hit(geds.psd, model)
                    )

                steps = flatten_surface_steps(geds, sorted_uids)
                collected_nominal = collected_energy(
                    steps, fccd_mm, tier_hit_settings.dead_layer_fraction
                )
                for (_, dlf), (fccd_morph, hists) in morph_points.items():
                    # nominal (smeared) energy plus the change of collected energy
                    energy_morph = energy_hit + (
                        collected_energy(steps, fccd_morph, dlf) - collected_nominal
                    )
                    in_cat = in_category_hit
                    if fccd_thr is not None:
                        tagged = fccd_layer_energy(steps, fccd_morph) > fccd_thr
                        in_cat = in_cat | {
                            "is_fccd_tagged": tagged,
                            "not_fccd_tagged": ~tagged,
                        }
                    m1 = mul1_hits(energy_morph, hit_evt, is_good, thr)
                    fill_histograms(
                        hists,
                        energy_morph[m1],
                        uid_hit[m1],
                        {k: v[m1] for k, v in in_cat.items()},
                        group_uids,
                    )

        close([r for r in open_runs if last_job[r] == job])

    # the runs without events
    close(sorted(set(runlist) - done))

    # 6. the pdf of the simulation is the sum of the pdfs of its runs
    log.info("... writing %s", args.pdf_file)
    write_pdf_file(
        args.pdf_file,
        format_pdf_struct(sum_histograms, levels, sum_mul2_hist),
        nr_sim_events=n_primaries,
    )

    if morph:
        log.info("... writing the dead-layer grids")
        paths = [
            "/".join(("mul1", *combo, g))
            for combo, per_group in sum_histograms.items()
            for g in per_group
        ]

        def morph_pdfs(pars):
            hists = morph_points[(pars["fccd_sigma"], pars["dlf"])][1]
            point = format_pdf_struct(hists, levels)
            return {p: point[p] for p in paths}

        morph_output = Struct()
        for path, grid in build_pdf_grid(morph_pdfs, morph_axes).items():
            morph_output.add_field(path, grid)
        lh5.write(morph_output, "pdf_morph", args.pdf_file, wo_mode="append")


if __name__ == "__main__":
    main()
