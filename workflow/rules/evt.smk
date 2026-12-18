from functools import partial

from legendsimflow import patterns, aggregate
from legendsimflow.metadata import (
    deferred_tier_setting,
    evt_random_coincidences,
    opt_light_source_tables,
    get_tier_settings,
)

_evt_settings = get_tier_settings(config, "evt")
_skip_opt = _evt_settings.skip_opt
_skip_hit = _evt_settings.skip_hit

if _skip_opt and _skip_hit:
    raise WorkflowError("evt: skip_opt and skip_hit cannot both be True")

_tier_setting = partial(deferred_tier_setting, config)


rule gen_all_tier_evt:
    """Aggregate and produce all the `evt` tier files."""
    input:
        aggregate.gen_list_of_all_simid_outputs(config, tier="evt"),
        aggregate.gen_list_of_all_plots_outputs(config, tier="evt"),


rule build_tier_evt:
    """Produce an `evt` tier file.

    Event files re-organize the `hit` and `opt` tier data into a single,
    event-oriented table where each row correspond to an event.

    - a unified TCM is built from the `opt` and `hit` data. It is different
      from the `stp` tier TCM since it includes also the SiPM channels. With
      tracked photons, the `stp` TCM already lists them and is used as is;
    - each chunk of the unified TCM is partitioned according to the livetime
      span of each run (see the `make_simstat_partition_file` rule);
    - fields from lower tiers are restructured into events;
    - new event-level fields are computed and stored in the output file;
    - with ``store_vtx``, the primary vertex of each event and the energies of
      the primary particles are added from the `stp` file as `vtx`;
    - optionally, random-coincidence (RC) SiPM data from real evt files is
      added as `spms/rc_energy` and `spms/rc_time` (controlled by
      ``add_random_coincidences`` in ``tier/evt/{experiment}/settings.yaml``).
      The RC channels are matched to the simulated ones by name, through the
      rawids of the run they are drawn from.

    A top-level `detector_uids` struct mapping detector names to reboost UIDs
    (union of hit and opt tiers) is also written, to enable downstream
    per-group filtering in the `pdf` tier.

    :::{warning}
    The random-coincidence evt files are discovered in the LEGEND-200 data
    production and are not inputs of this rule. The run information read from
    the metadata is not tracked either. After an update of either, force the
    rebuild with ``--forcerun build_tier_evt``. The detector usabilities and
    rawids come from the caches of `cache_detector_usabilities`, which are not
    rebuilt when the metadata changes (see there).
    :::

    Uses wildcards `simid` and `jobid`.
    """
    message:
        "Producing output file for job evt.{wildcards.simid}.{wildcards.jobid}"
    input:
        stp_file=patterns.output_simjob_filename(config, tier="stp"),
        opt_file=lambda wc: (
            []
            if _skip_opt
            else [
                patterns.output_simjob_filename(
                    config, tier="opt", simid=wc.simid, jobid=wc.jobid
                )
            ]
        ),
        hit_file=lambda wc: (
            []
            if _skip_hit
            else [
                patterns.output_simjob_filename(
                    config, tier="hit", simid=wc.simid, jobid=wc.jobid
                )
            ]
        ),
        simstat_part_file=patterns.simstat_part_filename(config),
        usability=rules.cache_detector_usabilities.output.usability,
        rawid=rules.cache_detector_usabilities.output.rawid,
    params:
        add_random_coincidences=_tier_setting("evt", "add_random_coincidences"),
        geds_energy_thr_kev=(
            None if _skip_hit else _tier_setting("evt", "geds_energy_thr_kev")
        ),
        geds_store_energy_thr_kev=(
            None if _skip_hit else _tier_setting("evt", "geds_store_energy_thr_kev")
        ),
        spms_energy_thr_pe=_tier_setting("evt", "spms_energy_thr_pe"),
        lar_veto_multiplicity_thr=_tier_setting("evt", "lar_veto_multiplicity_thr"),
        lar_veto_energy_sum_pe_thr=_tier_setting("evt", "lar_veto_energy_sum_pe_thr"),
        scintillator_tables=(
            None if _skip_opt else lambda wc: opt_light_source_tables(config)
        ),
        skip_opt=_skip_opt,
        skip_hit=_skip_hit,
        store_vtx=_tier_setting("evt", "store_vtx"),
        # the l200data path only, not the files read from it (see the docstring)
        random_coincidences=lambda wc: evt_random_coincidences(config),
    output:
        patterns.output_simjob_filename(config, tier="evt"),
    log:
        patterns.log_filename(config, tier="evt"),
    benchmark:
        patterns.benchmark_filename(config, tier="evt")
    script:
        "../src/legendsimflow/scripts/tier/evt.py"
