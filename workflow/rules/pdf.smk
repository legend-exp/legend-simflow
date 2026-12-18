from pathlib import Path

from snakemake.logging import logger

from legendsimflow import aggregate, patterns, utils
from legendsimflow.metadata import get_tier_settings, hpge_fccds, runinfo

_pdf_settings = get_tier_settings(config, "pdf")
_evt_settings = get_tier_settings(config, "evt")
_hit_settings = get_tier_settings(config, "hit")

# the files of the runs, kept only with the build_runwise_pdfs setting
_pdf_outputs = {"pdf_file": patterns.output_tier_pdf_filename(config)}
if _pdf_settings.build_runwise_pdfs:
    _pdf_outputs["run_dir"] = directory(patterns.tier_pdf_run_dirname(config))


def smk_pdf_hpge_detectors(wildcards) -> list[str]:
    """The HPGe detectors with a detector group of their own, see `build_hpge_detector_pdfs`."""
    if not _pdf_settings.build_hpge_detector_pdfs:
        return []
    smk_load_hpge_cache()
    return HPGES_ON


if _pdf_settings.build_l200data_pdfs and config.paths.get("l200data") is None:
    logger.warning(
        "build_l200data_pdfs is set but paths.l200data is not: "
        "the LEGEND-200 data histograms are not built"
    )


rule gen_all_tier_pdf:
    """Aggregate and produce all the `pdf` tier files.

    No wildcards are used.
    """
    input:
        aggregate.gen_list_of_all_tier_pdf_outputs(config),


rule archive_pdfs:
    """Archive all pdf tier files into a single tarball.

    Must be triggered manually with ``snakemake archive_pdfs`` — it is not
    part of the default ``all`` target. Collects all LH5 files produced under
    ``tier/pdf/`` and packs them into ``tarballs/<cycle>-pdfs.tar.xz``,
    preserving the directory tree structure.

    No wildcards are used.
    """
    localrule: True
    input:
        aggregate.gen_list_of_all_tier_pdf_outputs(config),
    output:
        patterns.pdf_tarball_filename(config),
    run:
        from pathlib import Path
        from legendsimflow.archive import create_pdfs_tarball

        create_pdfs_tarball(
            pdf_dir=config.paths.tier.pdf,
            output=Path(output[0]),
            prefix=Path(output[0]).name.removesuffix(".tar.xz"),
        )


rule build_tier_pdf:
    """Produce the `pdf` tier files of a simulation: one per run, and their sum.

    Reads the `evt` tier events of the simulation, once and in the order of the
    jobs, and bins the events of each run (see the `make_simstat_partition_file`
    rule) into histograms (the PDFs), with the event selection of
    {mod}`legendsimflow.selections`. The simulated primaries are shared among the
    runs in proportion to their livetime, with
    {func}`legendsimflow.partitioning.primaries_per_run`. The file of a run is
    written as soon as all its events are read; the file of the simulation is
    the sum of the runs. Without the `build_runwise_pdfs` setting of the `pdf`
    tier, only the sum is written. With the `build_hpge_detector_pdfs` setting,
    each HPGe detector ON in at least one run of the Simflow (from the
    `cache_modelable_hpges` checkpoint) is a detector group of its own.

    Uses wildcard `simid`.
    """
    message:
        "Producing output file for job pdf.{wildcards.simid}"
    input:
        evt_files=lambda wildcards: aggregate.gen_list_of_simid_outputs(
            config, tier="evt", simid=wildcards.simid
        ),
        simstat_part_file=patterns.simstat_part_filename(config),
        # params.hpge_detectors reads the modelable-HPGe checkpoint
        _hpge_cache=(
            smk_wait_for_hpge_cache if _pdf_settings.build_hpge_detector_pdfs else []
        ),
    params:
        runlist=lambda wildcards: aggregate.get_runlist(config, wildcards.simid),
        hpge_detectors=smk_pdf_hpge_detectors,
        # surfaced so Snakemake invalidates outputs when the regex map changes
        detector_groups=_pdf_settings.detector_groups,
        fccd_tag_energy_thr_kev=_pdf_settings.fccd_tag_energy_thr_kev,
        morph_dead_layer=_pdf_settings.morph_dead_layer,
        morph_grid=_pdf_settings.morph_grid,
        morph_fixed_grid=_pdf_settings.morph_fixed_grid,
        morph_min_fccd_in_mm=_pdf_settings.morph_min_fccd_in_mm,
        surface_depth_in_mm=_hit_settings.surface_depth_in_mm,
        dead_layer_fraction=_hit_settings.dead_layer_fraction,
        fccd_in_mm=(
            (lambda wc: hpge_fccds(config.metadata))
            if _pdf_settings.fccd_tag_energy_thr_kev is not None
            or _pdf_settings.morph_dead_layer
            else None
        ),
    output:
        **_pdf_outputs,
    log:
        patterns.log_tier_pdf_filename(config),
    benchmark:
        patterns.benchmark_tier_pdf_filename(config)
    script:
        "../src/legendsimflow/scripts/tier/pdf.py"


rule build_pdf_from_l200data:
    """Histogram the LEGEND-200 data of a run in the format of the `pdf` tier.

    Reads the `evt` (or `pet`) tier files of the run from `paths.l200data`,
    selects the events as `build_tier_pdf` does (see
    {mod}`legendsimflow.selections`) and writes the histograms of each
    category and detector group in the same layout, with the livetime of the
    run in place of the number of simulated events. The A/E of the detectors
    that the simulation does not model is invalid, as in the simulation.
    `merge_l200data_pdfs` sums the runs. Only with `paths.l200data` and the
    `build_l200data_pdfs` setting of the `pdf` tier. The
    detector groups are those of `build_tier_pdf`.

    :::{warning}
    The channel map of the run is read from the metadata and is not tracked.
    After a change, force the rebuild with
    ``--forcerun build_pdf_from_l200data``.
    :::

    Uses wildcard `runid`.
    """
    message:
        "Histogramming the data of run {wildcards.runid} in the pdf tier format"
    input:
        evt_files=lambda wildcards: utils.lookup_evt_files(
            config.paths.l200data,
            wildcards.runid,
            utils.get_evt_tier_name(config.paths.l200data),
        ),
        # params.modeled_detectors reads the modelable-HPGe checkpoint
        _hpge_cache=smk_wait_for_hpge_cache,
    params:
        hpge_detectors=smk_pdf_hpge_detectors,
        modeled_detectors=lambda wildcards: sorted(
            smk_load_hpge_cache()[wildcards.runid]
        ),
        detector_groups=_pdf_settings.detector_groups,
        geds_energy_thr_kev=_evt_settings.geds_energy_thr_kev,
        skip_opt=_evt_settings.skip_opt,
        lar_veto_multiplicity_thr=_evt_settings.lar_veto_multiplicity_thr,
        lar_veto_energy_sum_pe_thr=_evt_settings.lar_veto_energy_sum_pe_thr,
        simulate_psd=_hit_settings.simulate_psd,
        simulate_psd_with_psl=_hit_settings.simulate_psd_with_psl,
        livetime_in_s=lambda wc: runinfo(config.metadata, wc.runid).livetime_in_s,
    output:
        patterns.output_l200data_pdf_filename(config),
    log:
        patterns.log_l200data_pdf_filename(config),
    script:
        "../src/legendsimflow/scripts/build_pdf_from_l200data.py"


rule merge_l200data_pdfs:
    """Sum the data histograms of all runs of the Simflow into one `pdf` tier file.

    Adds the histograms of `build_pdf_from_l200data` over the runs, and their
    livetimes, with {func}`legendsimflow.pdf.merge_pdf_files`. The output
    sits next to the simulated PDFs, which cover the same runs.

    No wildcards are used.
    """
    message:
        "Merging the data histograms of all runs"
    localrule: True
    input:
        aggregate.gen_list_of_all_l200data_pdf_outputs(config),
    output:
        patterns.output_merged_l200data_pdf_filename(config),
    run:
        from legendsimflow.pdf import merge_pdf_files

        merge_pdf_files(input, output[0])
