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

"""Rules to compute the simulation parameters (`par` step)."""

from pathlib import Path

from legendsimflow import aggregate, patterns, utils
from legendsimflow.exceptions import SimflowConfigError
from legendsimflow.hpge_pars import currmod_data_cal_run
from legendsimflow.metadata import (
    get_par_settings,
    hpge_impurity_model,
    run_livetimes,
    simpars,
)

# tuned HPGe impurity profiles, from a separate impurity-tuning production
_impurity_model = config.paths.get("hpge_impurity_model", None)
_impurity_opt = f"--impurity {_impurity_model}" if _impurity_model else ""

# legend1000-metadata holds only default records, the SSD rules read the HPGe
# records from a temporary folder written by write_l1000_hpge_metadata
_is_l1000 = config.metadata_repo == "legend1000-metadata"
_l1000_hpge_metadata = config.paths.generated / "compiled_metadata"
_hpge_metadata = _l1000_hpge_metadata if _is_l1000 else config.paths.metadata

# SolidStateDetectors.jl settings, passed to the Julia scripts as options. The
# impurity scan can use its own grid size
_ssd = get_par_settings(config, "ssd")
_ssd_opts = (
    f"--refinement-limits {' '.join(map(str, _ssd.ssd_refinement_limits))}"
    f" --padding {_ssd.padding}"
)
_ssd_scan_grid_size = _impurity_settings.ssd.grid_size_in_mm
if _ssd_scan_grid_size is None:
    _ssd_scan_grid_size = _ssd.grid_size_in_mm

# impurity curve for HPGes without a valid one in the crystal metadata
_modeling = get_par_settings(config, "modeling")
_default_impurity_opt = ""
if _modeling.use_default_impurity_curve:
    _default_curve = _modeling.default_impurity_curve
    _default_impurity_opt = "--default-impurity-curve " + " ".join(
        [_default_curve.model]
        + [f"{k}={v}" for k, v in _default_curve.parameters.items()]
    )
# the tuned impurity model provides the curve of all its detectors
_psd_default_impurity_opt = "" if _impurity_model else _default_impurity_opt


def smk_curr_mwa(wildcards):
    return utils.lookup_curr_mw_pars(
        config.paths.get("l200data", None),
        settings=get_par_settings(config, "elecmod").curr_mwa,
    )


def smk_simpars(par):
    return lambda wc: simpars(
        config.metadata, par, wc.runid, config.experiment, default=None
    )


rule gen_all_tier_par:
    """Produce all `par` step outputs."""
    input:
        aggregate.gen_list_of_all_par_outputs(config),
        lambda wc: aggregate.gen_list_of_all_plots_outputs(
            config, tier="par", cache=smk_load_hpge_cache() if _simulate_psd else None
        ),
        patterns.output_impurity_model_filename(config) if _tune_impurity else [],


rule make_simstat_partition_file:
    """Create the simulation event statistics partitioning file.

    This rule maps chunks of event indices to partitions associated to the data
    taking runs specified in the "runlist" (from e.g. `config.runlist`) and
    stores them on disk as YAML files. The format is the following:

    ```yaml
    job_000:
      l200-p03-r001-phy: [0, 300]
      l200-p03-r002-phy: [301, 456]
    job_001:
      l200-p03-r002-phy: [0, 200]
      l200-p03-r003-phy: [201, 156]
    job_002:
      l200-p03-r003-phy: [0, 50]
    ```

    The events simulated in job `0` (456) are split between `r001` and `r002`.
    The partition corresponding to `r002` is however incomplete, and 200 events
    are taken from the simulation job `1`.

    The fraction of total simulated events (summed over all simulation jobs)
    that belong to a partition is determined by weighting with the fraction of
    livetime that belongs to that run.

    Uses wildcard `simid`.
    """
    input:
        stp_files=lambda wildcards: aggregate.gen_list_of_simid_outputs(
            config, tier="stp", simid=wildcards.simid
        ),
    params:
        # not used by the script, which reads the same values: they are here
        # only to rerun the rule when they change
        runlist=lambda wc: aggregate.get_runlist(config, wc.simid),
        livetimes=lambda wc: run_livetimes(
            config.metadata, aggregate.get_runlist(config, wc.simid)
        ),
    output:
        patterns.simstat_part_filename(config),
    log:
        patterns.log_simstat_part_filename(config),
    script:
        "../src/legendsimflow/scripts/make_simstat_partition_file.py"


rule write_l1000_hpge_metadata:
    """Write the LEGEND-1000 HPGe diode and crystal records for the SSD rules.

    `legend1000-metadata` holds only default records. This writes the records of
    all HPGes in the channel list, under `hardware/detectors/germanium`, to a
    temporary folder. Snakemake deletes it when the SSD jobs are done.

    :::{warning}
    The metadata is not tracked. After a change of the HPGe records, force the
    rebuild of the SSD outputs with
    ``--forcerun build_hpge_drift_time_map build_hpge_pulse_shape_library``.
    :::
    """
    output:
        temp(directory(_l1000_hpge_metadata)),
    run:
        config.metadata.write_hardware_detectors_germanium_folder(output[0])


def smk_hpge_psd_simulation_inputs(wildcards):
    """Prepare inputs for the HPGe PSD simulation (SSD) rules."""
    _m = Path(config.paths.metadata)

    if _is_l1000:
        return {
            "hpge_metadata": rules.write_l1000_hpge_metadata.output,
            "_dummy": rules._init_julia_env.output,
        }

    meta = config.metadata.hardware.detectors.germanium.diodes[wildcards.hpge_detector]
    ids = {"bege": "B", "coax": "C", "ppc": "P", "icpc": "V"}
    crystal_name = (
        ids[meta.type] + format(meta.production.order, "02d") + meta.production.crystal
    )

    diode = _m / f"hardware/detectors/germanium/diodes/{wildcards.hpge_detector}.yaml"
    crystal = _m / f"hardware/detectors/germanium/crystals/{crystal_name}.yaml"

    # without a crystal file the default impurity curve is used
    return {
        "detdb_file": diode,
        "crydb_file": crystal if crystal.is_file() else [],
        "_dummy": rules._init_julia_env.output,
    }


rule build_hpge_drift_time_map:
    """Produce an HPGe drift-time map.

    Run a Julia script based on a pulse-shape simulation performed with the
    [`SolidStateDetectors.jl`](https://juliaphysics.github.io/SolidStateDetectors.jl/stable/)
    package, using crystal geometry information from `legend-metadata` (for
    LEGEND-1000, from the output of `write_l1000_hpge_metadata`). The drift time
    recorded at each grid point is the time at which the simulated hole
    charge-collection signal reaches its maximum current (the argmax of the
    charge-signal derivative); one map is produced per crystal-axis angle.

    The output is one LH5 file per `(detector, voltage)` pair with a single
    top-level group named after the detector, holding the gridded map in the
    `(r, z)`-field format read back by {func}`reboost.hpge.load_hpge_rz_field`
    and consumed by {func}`reboost.hpge.drift_time_crystal_axes` when the
    `hit` tier is built:

    | Field                    | Type         | Units | Description                                                                                                       |
    | ------------------------ | ------------ | ----- | --------------------------------------------------------------------------------------------------------------- |
    | `r`                      | `Array`      | m     | Radial coordinates of the rectangular `(r, z)` grid.                                                             |
    | `z`                      | `Array`      | m     | Axial coordinates of the grid. The origin `(r, z) = (0, 0)` is the centre of the p+ contact.                     |
    | `drift_time_<angle>_deg` | `Array` (2D) | ns    | Drift time over the `(r, z)` grid at crystal-axis azimuth `<angle>`. Pixels outside the detector profile hold NaN. |

    Uses wildcards `hpge_detector` and `hpge_voltage`.
    """
    message:
        "Generating drift-time map for HPGe detector {wildcards.hpge_detector} at {wildcards.hpge_voltage}V"
    input:
        unpack(smk_hpge_psd_simulation_inputs),
        jl_script="workflow/src/legendsimflow/scripts/make_hpge_psd_maps.jl",
    params:
        metadata_path=_hpge_metadata,
        impurity=lambda wc: hpge_impurity_model(config).get(wc.hpge_detector),
        ssd_opts=f"{_ssd_opts} --grid-size-in-mm {_ssd.grid_size_in_mm}",
        default_impurity_curve=_psd_default_impurity_opt,
    output:
        dtmap_file=patterns.output_dtmap_filename(config),
        info_file=patterns.output_dtmap_info_filename(config),
    log:
        patterns.log_dtmap_filename(config),
    benchmark:
        patterns.benchmark_dtmap_filename(config)
    # NOTE: not using the `script` directive here since Snakemake has no nice
    # way to handle package dependencies nor Project.toml
    shell:
        "julia --project=workflow/src/LegendSimflow.jl --threads 1"
        "  {input.jl_script}"
        "    --detector {wildcards.hpge_detector}"
        "    --compute-drift-time"
        "    --metadata {params.metadata_path}"
        "    {params.ssd_opts}"
        "    {params.default_impurity_curve}"
        f"   {_impurity_opt}"
        "    --opv {wildcards.hpge_voltage}"
        "    --output-file {output.dtmap_file}"
        "    --info-file {output.info_file} &> {log}"


rule merge_hpge_drift_time_maps:
    """Merge HPGe drift-time maps in a single file.

    Copy the top-level LH5 objects from each individual detector drift-time map
    file into a single merged file with `scripts/merge_hdf5_files.sh`.

    Uses wildcard `runid`.
    """
    message:
        "Merging HPGe drift-time map files for {wildcards.runid}"
    input:
        lambda wc: aggregate.gen_list_of_dtmaps(
            config, wc.runid, cache=smk_load_hpge_cache()
        ),
    output:
        patterns.output_dtmap_merged_filename(config),
    shell:
        "bash workflow/src/legendsimflow/scripts/merge_hdf5_files.sh {output} {input}"


rule aggregate_hpge_ssd_modeling_info:
    """Aggregate the HPGe SSD-modeling provenance into a `detinfo` file.

    Each `build_hpge_drift_time_map` job writes, next to its LH5 map, a small
    YAML sidecar holding the SSD simulation provenance scalars for that
    `(detector, voltage)` pair (impurity scaling factor, measured and simulated
    depletion voltages). This rule collects those sidecars and pivots them into
    a single `pars/detinfo/hpge_ssd_modeling.yaml` mapping `runid -> detector ->
    {impurity_scaling_factor, measured_depletion_voltage_in_V,
    simulated_depletion_voltage_raw_in_V, simulated_depletion_voltage_in_V}`,
    following the `detinfo` convention (see {ref}`par-detinfo`).

    No wildcards are used.
    """
    localrule: True
    message:
        "Aggregating HPGe SSD-modeling provenance into a detinfo file"
    input:
        lambda wc: aggregate.gen_list_of_dtmap_info_files(
            config, cache=smk_load_hpge_cache()
        ),
    params:
        # the output lists the modelable detectors of every run, which can
        # change without changing the input files
        hpge_cache=lambda wc: smk_load_hpge_cache(),
    output:
        patterns.detinfo_filename(config, "hpge_ssd_modeling"),
    run:
        import dbetto

        info = aggregate.collect_hpge_ssd_modeling_info(config, params.hpge_cache)
        dbetto.utils.write_dict(info, output[0])


rule plot_hpge_drift_time_maps:
    """Produce a validation plot of an HPGe drift-time map.

    Generates diagnostic plots of the computed drift-time map for a single
    detector at the specified operational voltage.

    Uses wildcards `hpge_detector` and `hpge_voltage`.
    """
    message:
        "Plotting drift-time map for HPGe {wildcards.hpge_detector} at {wildcards.hpge_voltage}V"
    input:
        rules.build_hpge_drift_time_map.output.dtmap_file,
    output:
        patterns.plot_dtmap_filename(config),
    script:
        "../src/legendsimflow/scripts/plots/hpge_drift_time_maps.py"


rule build_hpge_pulse_shape_library:
    """Produce an (ideal) HPGe pulse-shape library.

    Run a Julia script based on a pulse-shape simulation performed with the
    [`SolidStateDetectors.jl`](https://juliaphysics.github.io/SolidStateDetectors.jl/stable/)
    package, using crystal geometry information from `legend-metadata` (for LEGEND-1000, from the output of `write_l1000_hpge_metadata`).
    It simulates the full charge-collection transient at every `(r, z, angle)` grid point. These are un-convolved (ideal) charge waveforms;
    the electronics transfer function is applied later, in `convolve_hpge_ideal_pulse_shape_lib`.

    The output is one LH5 file per `(detector, voltage)` pair with a single
    top-level group named after the detector:

    | Field                  | Type         | Units | Description                                                                  |
    | ---------------------- | ------------ | ----- | --------------------------------------------------------------------------- |
    | `r`                    | `Array`      | m     | Radial coordinates of the simulation grid.                                  |
    | `z`                    | `Array`      | m     | Axial coordinates of the simulation grid.                                   |
    | `dt`                   | `Scalar`     | ns    | Time step between waveform samples.                                         |
    | `waveform_<angle>_deg` | `Array` (3D) |       | Ideal charge waveforms at azimuth `<angle>`, shape `(n_z, n_r, n_samples)`. |

    The sample times of a waveform are `t_i = i * dt` (no `t0` offset is stored).

    Uses wildcards `hpge_detector` and `hpge_voltage`.
    """
    message:
        "Generating pulse-shape library for HPGe detector {wildcards.hpge_detector} at {wildcards.hpge_voltage}V"
    input:
        unpack(smk_hpge_psd_simulation_inputs),
        jl_script="workflow/src/legendsimflow/scripts/make_hpge_psd_maps.jl",
    params:
        metadata_path=_hpge_metadata,
        impurity=lambda wc: hpge_impurity_model(config).get(wc.hpge_detector),
        ssd_opts=f"{_ssd_opts} --grid-size-in-mm {_ssd.grid_size_in_mm}",
        default_impurity_curve=_psd_default_impurity_opt,
    output:
        patterns.output_ideal_psl_filename(config),
    log:
        patterns.log_ideal_psl_filename(config),
    benchmark:
        patterns.benchmark_ideal_psl_filename(config)
    # NOTE: not using the `script` directive here since Snakemake has no nice
    # way to handle package dependencies nor Project.toml
    shell:
        "julia --project=workflow/src/LegendSimflow.jl --threads 1"
        "  {input.jl_script}"
        "    --detector {wildcards.hpge_detector}"
        "    --metadata {params.metadata_path}"
        "    {params.ssd_opts}"
        "    {params.default_impurity_curve}"
        f"   {_impurity_opt}"
        "    --opv {wildcards.hpge_voltage}"
        "    --output-file {output} &> {log}"


rule convolve_hpge_ideal_pulse_shape_lib:
    """Convolve ideal HPGe pulse-shape libraries with electronics response.

    Produce one realistic pulse-shape library per detector and run by selecting
    the ideal library for the detector operational voltage in that run and
    convolving it with the electronics parameters (`sigma`, `tau`) from a merged
    electronics-model YAML file, then differentiating, moving-window-averaging,
    aligning, and normalising to obtain current waveforms.

    The output is one LH5 file per `(runid, detector)` pair with a top-level
    group named after the detector, in the pulse-shape-library format read back
    by {func}`reboost.hpge.load_hpge_pulse_shape_library` when the `hit`
    tier is built:

    | Field                    | Type         | Units | Description                                                                                            |
    | ------------------------ | ------------ | ----- | ----------------------------------------------------------------------------------------------------- |
    | `r`                      | `Array`      | mm    | Radial coordinates of the simulation grid (converted from metres).                                    |
    | `z`                      | `Array`      | mm    | Axial coordinates of the simulation grid (converted from metres).                                     |
    | `dt`                     | `Scalar`     | ns    | Sampling time step of the realistic current waveforms.                                                |
    | `t0`                     | `Scalar`     | ns    | Global time offset: time of the alignment index relative to the current peak.                         |
    | `waveform_<angle>_deg`   | `Array` (3D) |       | Processed, normalised current waveforms at azimuth `<angle>`, shape `(n_r, n_z, n_samples)`; NaN outside the detector. |
    | `drift_time_<angle>_deg` | `Array` (2D) | ns    | Drift time per `(r, z)` pixel at azimuth `<angle>`, shape `(n_r, n_z)`; NaN outside the detector.       |

    The current-waveform sample times are `t_i = t0 + i * dt`. The drift time
    is the filtered-current peak (the alignment sample, like `tp_aoe_max` in
    data) measured from the energy deposition time; electronics delays are kept.

    Uses wildcards `runid` and `hpge_detector`.
    """
    message:
        "Convolving ideal pulse-shape library for detector {wildcards.hpge_detector} in {wildcards.runid}"
    input:
        ideal_psl=lambda wc: patterns.output_ideal_psl_filename(
            config,
            hpge_detector=wc.hpge_detector,
            hpge_voltage=smk_load_hpge_cache()[wc.runid][wc.hpge_detector][
                "operational_voltage_in_V"
            ],
        ),
        electronics_model=lambda wc: patterns.output_elecmod_merged_filename(
            config, runid=wc.runid
        ),
    params:
        _curr_mwa=smk_curr_mwa,
    output:
        psl_file=patterns.output_realistic_psl_filename(config),
        plot_file=patterns.plot_realistic_psl_filename(config),
    log:
        patterns.log_realistic_psl_filename(config),
    benchmark:
        patterns.benchmark_realistic_psl_filename(config)
    script:
        "../src/legendsimflow/scripts/make_hpge_realistic_pulse_shape_lib.py"


rule merge_hpge_realistic_psls:
    """Merge HPGe realistic PSL in a single file.

    Copy the top-level LH5 objects from each individual detector realistic-PSL
    file into a single merged file with `scripts/merge_hdf5_files.sh`.

    Uses wildcard `runid`.
    """
    message:
        "Merging HPGe realistic psl files for {wildcards.runid}"
    input:
        lambda wc: aggregate.gen_list_of_realistic_psls(
            config, wc.runid, cache=smk_load_hpge_cache()
        ),
    output:
        patterns.output_realistic_psl_merged_filename(config),
    shell:
        "bash workflow/src/legendsimflow/scripts/merge_hdf5_files.sh {output} {input}"


rule extract_current_pulse_model:
    """Extract the HPGe current-pulse model.

    Perform a fit of current signals recorded in LEGEND-200 and stores the
    best-fit model parameters in a YAML file.

    :::{warning}
    This rule does not have the relevant LEGEND-200 data files as input, since
    they are dynamically discovered and this would therefore slow down the DAG
    generation. The channel map is read from the metadata and is not tracked
    either. After an update of either, force the rebuild with
    ``--forcerun extract_current_pulse_model``.
    :::

    Uses wildcards `runid` and `hpge_detector`.
    """
    message:
        "Extracting current model for detector {wildcards.hpge_detector} in {wildcards.runid}"
    # NOTE: we don't list the file dependencies here because they are
    # dynamically generated, and that would slow down the DAG generation
    params:
        # tracks only the path of the data production, not the files read from
        # it (see the docstring)
        _l200data=config.paths.get("l200data", None),
        _currmod=smk_simpars("geds.currmod"),
        _cal_runid=lambda wc: currmod_data_cal_run(config, wc.runid),
    output:
        pars_file=temp(patterns.output_currmod_filename(config)),
        plot_file=patterns.plot_currmod_filename(config),
    log:
        patterns.log_currmod_filename(config),
    script:
        "../src/legendsimflow/scripts/extract_hpge_current_pulse_model.py"


rule merge_current_pulse_model_pars:
    """Merge the HPGe current-pulse model parameters in a single file per `runid`.

    Collect the individual best-fit parameter files (one per detector) and
    write them into a single YAML file keyed by detector name.

    Uses wildcard `runid`.
    """
    message:
        "Merging current model parameters in {wildcards.runid}"
    input:
        lambda wc: aggregate.gen_list_of_currmods(
            config, wc.runid, cache=smk_load_hpge_cache()
        ),
    params:
        # materialize the HPGe list here so the run: block can map file
        # indices back to detector names without calling back into the cache
        hpges=lambda wc: list(smk_load_hpge_cache()[wc.runid]),
    output:
        patterns.output_currmod_merged_filename(config),
    run:
        import dbetto

        # NOTE: this is guaranteed to be sorted as in the input file list
        hpges = params.hpges

        out_dict = {}
        for i, f in enumerate(input):
            out_dict[hpges[i]] = dbetto.utils.load_dict(f)

        dbetto.utils.write_dict(out_dict, output[0])


def smk_extract_hpge_aoemean_energy_dependence_inputs(wildcards):
    """Inputs for the per-detector A/E energy-correction fit.

    ``simid_regex`` is resolved here (at DAG-build time) so the dependency edge
    to the pre-correction hit files actually exists in the graph.
    """
    regex = get_par_settings(config, "aoemeanmod").simid_regex
    return {
        "hit_files": aggregate.gen_list_of_precorr_hit_outputs_matching(config, regex)
    }


rule extract_hpge_aoemean_energy_dependence:
    """Fit the A/E energy-dependence correction for one HPGe detector.

    Reads raw (uncorrected) A/E vs. energy from the temporary pre-correction
    `hit` files (`build_tier_hit_precorr`) for simulation IDs matching
    `simid_regex` (default ``sis*_z*_slot*_Pb212_to_Pb208``, overridable via the `aoemeanmod` par
    settings) and fits the energy dependence with `pygama.pargen.AoE_cal.CalAoE`,
    mirroring the LEGEND-200 data calibration procedure. Only built when the
    `two_pass_aoe_correction` hit-tier setting is enabled.

    :::{warning}
    The LEGEND-200 data files of the validation fit are found when the job runs
    and are not inputs of this rule. After an update, force the rebuild with
    ``--forcerun extract_hpge_aoemean_energy_dependence``.
    :::

    Uses wildcard `hpge_detector`.
    """
    message:
        "Extracting A/E energy-dependence correction for detector {wildcards.hpge_detector}"
    input:
        unpack(smk_extract_hpge_aoemean_energy_dependence_inputs),
    params:
        # tracks only the path of the data production, not the files read from
        # it (see the docstring)
        _l200data=config.paths.get("l200data", None),
    output:
        pars_file=temp(patterns.output_aoemeanmod_filename(config)),
        plot_file=patterns.plot_aoemeanmod_filename(config),
    log:
        patterns.log_aoemeanmod_filename(config),
    script:
        "../src/legendsimflow/scripts/extract_hpge_aoemean_energy_dependence.py"


rule merge_hpge_aoemean_energy_dependence_pars:
    """Merge the per-detector A/E energy-dependence corrections into one file.

    Collect each detector's `energy_corrections` block into a single
    detector-keyed YAML matching the schema consumed by the `hit` tier (no
    `default` entry). Global and run-independent, unlike the currmod/elecmod
    merges.

    No wildcards are used.
    """
    message:
        "Merging A/E energy-dependence corrections"
    input:
        lambda wc: aggregate.gen_list_of_aoemeanmods(
            config, cache=smk_load_hpge_cache()
        ),
    params:
        # materialize the HPGe list here so the run: block can map file indices
        # back to detector names
        hpges=lambda wc: aggregate.gen_list_of_all_modelable_hpges(
            smk_load_hpge_cache()
        ),
    output:
        patterns.output_aoemeanmod_merged_filename(config),
    run:
        import dbetto

        # NOTE: this is guaranteed to be sorted as in the input file list
        hpges = params.hpges

        out_dict = {}
        for i, f in enumerate(input):
            out_dict[hpges[i]] = dbetto.utils.load_dict(f)["energy_corrections"]

        dbetto.utils.write_dict(out_dict, output[0])


# whether superpulses are built one file per (run, detector) instead of a single
# file per detector accumulating all runs; drives both the producer rule below
# and the consumer `extract_electronics_model_pars`
_build_per_runid = get_par_settings(config, "superpulses").build_per_runid
if _build_per_runid and _tune_impurity:
    raise SimflowConfigError(
        "build_per_runid is not supported with tune_hpge_impurities_on_data",
        "pars.superpulses.settings",
    )


def smk_hpge_single_voltage(wildcards):
    """Return the operational voltage of a detector, required equal in all runs."""
    opvs = {
        dets[wildcards.hpge_detector]["operational_voltage_in_V"]
        for dets in smk_load_hpge_cache().values()
        if wildcards.hpge_detector in dets
    }
    if len(opvs) != 1:
        msg = (
            f"detector {wildcards.hpge_detector} has operational voltages "
            f"{sorted(opvs)} across runs, but its superpulses and pulse-shape "
            "scan combine all runs; set build_per_runid in the superpulses "
            "settings or split the production"
        )
        raise SimflowConfigError(msg)
    return opvs.pop()


rule build_superpulses_from_data:
    """Build HPGe data superpulses (average waveforms per drift-time slice).

    Accumulate waveforms from LEGEND-200 data per detector (across all configured
    runs, or per run when `build_per_runid` is set) and average them within
    drift-time slices to form "super" pulses, after a self-similarity chi2 cut.

    The output LH5 file contains one group per drift-time slice, named
    `{detector}/dt_{lo}_{hi}_ns/`, each holding:

    | Field                  | Type     | Units             | Description                                                     |
    | ---------------------- | -------- | ----------------- | --------------------------------------------------------------- |
    | `charge_wf`            | `Array`  | ADC/cuspEmax      | Average normalised charge waveform.                             |
    | `current_wf`           | `Array`  | (ADC/cuspEmax)/ns | Average current waveform.                                       |
    | `charge_time_axis`     | `Array`  | ns                | Time axis for the charge waveform, aligned to `tp_aoe_max = 0`. |
    | `current_time_axis`    | `Array`  | ns                | Time axis for the current waveform.                             |
    | `drift_time_center`    | `Scalar` | ns                | Centre of the drift-time bin.                                   |
    | `drift_time_lo`        | `Scalar` | ns                | Lower bound of the drift-time bin.                              |
    | `drift_time_hi`        | `Scalar` | ns                | Upper bound of the drift-time bin.                              |
    | `energy_lo`            | `Scalar` | keV               | Lower bound of the energy selection.                            |
    | `energy_hi`            | `Scalar` | keV               | Upper bound of the energy selection.                            |
    | `detector`             | `Scalar` |                   | Detector name string.                                           |
    | `n_events_preliminary` | `Scalar` |                   | Waveforms before the chi2 cut.                                  |
    | `n_events_final`       | `Scalar` |                   | Waveforms after the chi2 cut.                                   |

    :::{warning}
    The LEGEND-200 data files are found when the job runs and are not inputs of
    this rule. The calibration run and the channel map of each run are read
    from the metadata and are not tracked either. After an update of either,
    force the rebuild with ``--forcerun build_superpulses_from_data``.
    :::

    Uses wildcard `hpge_detector`, and `runid` if per-run superpulses are
    requested (`build_per_runid`).
    """
    message:
        "Building data superpulses for detector {wildcards.hpge_detector}"
    input:
        # params.opv reads the modelable-HPGe checkpoint
        _hpge_cache=[] if _build_per_runid else smk_wait_for_hpge_cache,
    params:
        # all runs of the Simflow, whether or not the detector is modelable in
        # them: the superpulses are a useful product on their own
        runids=lambda wc: (
            [wc.runid]
            if _build_per_runid
            else sorted(aggregate.gen_list_of_all_runids(config))
        ),
        # superpulses averaged over runs must not mix operational voltages
        opv=lambda wc: None if _build_per_runid else smk_hpge_single_voltage(wc),
        _superpulses_settings=get_par_settings(config, "superpulses"),
        # tracks only the path of the data production, not the files read from
        # it (see the docstring)
        _l200data=config.paths.get("l200data", None),
    output:
        superpulses=patterns.output_superpulses_filename(
            config, build_per_runid=_build_per_runid
        ),
        plots=patterns.plot_superpulses_filename(
            config, build_per_runid=_build_per_runid
        ),
    log:
        patterns.log_superpulses_filename(config, build_per_runid=_build_per_runid),
    script:
        "../src/legendsimflow/scripts/build_superpulses_from_data.py"


rule build_hpge_psl_scan:
    """Produce ideal HPGe pulse-shape libraries over an impurity-curve grid.

    Run the same Julia simulation as `build_hpge_pulse_shape_library`, at the
    detector operational voltage, for every point of a grid in impurity-profile
    slope and depletion voltage. The grid is read from
    `simprod/config/pars/{experiment}/geds/ssd/scan_settings.yaml`. The
    spacing of the (r, z) waveform grid is `ssd.grid_size_in_mm` of the
    impurity-tuning settings, if set, otherwise the one of the SSD settings.
    The output LH5 file holds, under the detector group, one ideal library per
    grid point and the grid description, in the format checked by
    {func}`legendsimflow.psl.validate_ssd_scan_grid`, and the impurity curve
    the slopes apply to (`impurity_curve`).

    Uses wildcard `hpge_detector`.
    """
    message:
        "Generating pulse-shape library scan for HPGe detector {wildcards.hpge_detector}"
    input:
        unpack(smk_hpge_psd_simulation_inputs),
        jl_script="workflow/src/legendsimflow/scripts/make_hpge_ideal_pulse_shape_lib_scan.jl",
        scan_settings=Path(config.paths.metadata)
        / f"simprod/config/pars/{config.experiment}/geds/ssd/scan_settings.yaml",
        # params.opv reads the modelable-HPGe checkpoint
        _hpge_cache=smk_wait_for_hpge_cache,
    params:
        metadata_path=_hpge_metadata,
        opv=smk_hpge_single_voltage,
        ssd_opts=f"{_ssd_opts} --grid-size-in-mm {_ssd_scan_grid_size}",
        default_impurity_curve=_default_impurity_opt,
    output:
        patterns.output_psl_scan_filename(config),
    log:
        patterns.log_psl_scan_filename(config),
    benchmark:
        patterns.benchmark_psl_scan_filename(config)
    threads: 8
    # NOTE: not using the `script` directive here since Snakemake has no nice
    # way to handle package dependencies nor Project.toml
    shell:
        "julia --project=workflow/src/LegendSimflow.jl --threads {threads}"
        "  {input.jl_script}"
        "    --detector {wildcards.hpge_detector}"
        "    --metadata {params.metadata_path}"
        "    {params.ssd_opts}"
        "    {params.default_impurity_curve}"
        "    --scan-settings {input.scan_settings}"
        "    --opv {params.opv}"
        "    --output-file {output} &> {log}"


rule extract_elecmod_scan:
    """Fit the HPGe electronics-response model at each impurity-curve grid point.

    Repeat the fit of `extract_electronics_model_pars` against the data
    superpulses for every ideal library of `build_hpge_psl_scan`. The output
    YAML is keyed by detector and holds the fit result per grid point
    (`psl_scan`), the grid description (`grid_info`) and the point with the
    smallest RMS (`best_fit`).

    Uses wildcard `hpge_detector`.
    """
    message:
        "Extracting electronics model scan for detector {wildcards.hpge_detector}"
    input:
        ideal_psl_scan=rules.build_hpge_psl_scan.output[0],
        superpulses=patterns.output_superpulses_filename(config),
    params:
        # track the current smoothing so the rule reruns when it changes
        _curr_mwa=smk_curr_mwa,
        _elecmod_settings=get_par_settings(config, "elecmod"),
    output:
        pars_file=patterns.output_elecmod_scan_filename(config),
        plot_file=patterns.plot_elecmod_scan_filename(config),
    log:
        patterns.log_elecmod_scan_filename(config),
    script:
        "../src/legendsimflow/scripts/extract_hpge_elec_response_model_scan.py"


rule merge_electronics_model_scan_pars:
    """Merge the HPGe electronics-response model scan parameters in a single file.

    Collect the individual best-fit parameter files (one per detector) and
    write them into a single YAML file keyed by detector name.
    """
    message:
        "Merging electronics model parameters."
    input:
        lambda wc: aggregate.gen_list_of_elecmod_scans(
            config, cache=smk_load_hpge_cache()
        ),
    output:
        patterns.output_elecmod_scan_merged_filename(config),
    run:
        import dbetto

        out_dict = {}
        for i, f in enumerate(input):
            out_dict |= dbetto.utils.load_dict(f)

        dbetto.utils.write_dict(out_dict, output[0])


rule extract_drift_time_scan:
    """Compute simulated HPGe drift times at each impurity-curve grid point.

    Take the `stp` files of a simulation ID and compute the drift time of each
    event with every library of `build_hpge_psl_scan`, convolved with the
    best-fit electronics response of `extract_elecmod_scan`. Only events
    depositing more than `drift_time_scan.min_energy_in_keV` (default 1500
    keV) in the active volume are used, at most `drift_time_scan.max_events`
    (default all), both from the `impurityscan` par settings.

    Uses wildcards `hpge_detector` and `simid`.
    """
    message:
        "Extracting drift-time scan for detector {wildcards.hpge_detector} in {wildcards.simid}"
    input:
        stp_files=lambda wc: aggregate.gen_list_of_simid_outputs(
            config, tier="stp", simid=wc.simid
        ),
        geom=lambda wc: patterns.geom_gdml_filename(config, tier="stp", simid=wc.simid),
        psl_file=rules.build_hpge_psl_scan.output[0],
        elecmod=rules.extract_elecmod_scan.output.pars_file,
    params:
        # track the current smoothing so the rule reruns when it changes
        _curr_mwa=smk_curr_mwa,
        max_events=_impurity_settings.drift_time_scan.max_events,
        energy_cut=_impurity_settings.drift_time_scan.min_energy_in_keV,
    output:
        patterns.output_drift_time_scan_filename(config),
    log:
        patterns.log_drift_time_scan_filename(config),
    benchmark:
        patterns.benchmark_drift_time_scan_filename(config)
    script:
        "../src/legendsimflow/scripts/extract_drift_time_psl_tuning.py"


rule merge_hpge_drift_time_scans:
    """Merge the HPGe drift-time scans of a `simid` in a single file.

    Copy the top-level LH5 objects (one group per detector) from each
    detector drift-time scan file into a single merged file with
    `scripts/merge_hdf5_files.sh`.

    Uses wildcard `simid`.
    """
    message:
        "Merging HPGe drift-time scan files for {wildcards.simid}"
    input:
        lambda wc: patterns.output_drift_time_scan_filename(
            config,
            keep_list=True,
            hpge_detector=aggregate.gen_list_of_all_modelable_hpges(
                smk_load_hpge_cache()
            ),
            simid=wc.simid,
        ),
    output:
        patterns.output_drift_time_scan_merged_filename(config),
    shell:
        "bash workflow/src/legendsimflow/scripts/merge_hdf5_files.sh {output} {input}"


if _tune_impurity:
    for _simid in aggregate.gen_list_of_tuning_simids(config):
        _runs = aggregate.get_runlist(config, _simid)
        if len(_runs) != 1:
            raise SimflowConfigError(
                f"simid {_simid} must have a single run in its runlist, found {_runs}",
                "simflow-config.simlist",
            )


rule extract_hpge_impurity_models:
    """Fit the HPGe impurity-curve parameters of every modelable detector.

    Compare the drift-time distribution measured in LEGEND-200 data with the
    simulated ones of `merge_hpge_drift_time_scans` and pick the grid point
    with the smallest chi2. With `tune_hpge_impurities_on_data` the Simflow is a
    tuning-only production: the simulation IDs are the `simlist` of the
    Simflow configuration file, each holding a single run in its `runlist`
    (hit-tier simconfig), which is the data it is compared to. The output YAML is keyed by detector
    and holds the best-fit `slope` (dimensionless) and `depletion_voltage`
    (in V), and the `impurity_curve` of the scan that the slope applies to.

    :::{warning}
    This rule does not have the relevant LEGEND-200 data files as input, since
    they are dynamically discovered and this would therefore slow down the DAG
    generation. Therefore, remember to force-rerun if the input data is
    updated!
    :::

    No wildcards are used.
    """
    message:
        "Extracting HPGe impurity models"
    input:
        drift_time=aggregate.gen_list_of_merged_drift_time_scans(config),
        elecmod_file=patterns.output_elecmod_scan_merged_filename(config),
    params:
        data_path=config.paths.get("l200data", None),
        simids=aggregate.gen_list_of_tuning_simids(config),
        impurity_fit=_impurity_settings.impurity_fit,
        # the script reads the data of these runs
        runlists=lambda wc: aggregate.gen_tuning_runlists(config),
    output:
        pars_file=patterns.output_impurity_model_filename(config),
        plot_file=patterns.plot_impurity_model_filename(config),
    log:
        patterns.log_impurity_model_filename(config),
    script:
        "../src/legendsimflow/scripts/extract_hpge_impurity_model.py"


rule extract_electronics_model_pars:
    """Extract the HPGe electronics-response model.

    Fit the electronics transfer function (a Gaussian digitizer bandwidth `sigma`
    convolved with a causal exponential preamplifier decay `tau`) by comparing
    processed ideal PSL waveforms to the measured data superpulses. When a
    `default` key is present in the `elecmod` validity metadata the fit is
    bypassed and the metadata values are written directly. The fit settings are
    read from `settings.yaml` in the same `elecmod` metadata directory.

    The (temporary, per-detector) output YAML, consumed by
    `merge_electronics_model_pars`, contains:

    | Key        | Type             | Description                                                                                                  |
    | ---------- | ---------------- | ----------------------------------------------------------------------------------------------------------- |
    | `detector` | str              | Detector name.                                                                                              |
    | `sigma`    | float            | Fitted Gaussian sigma of the digitizer bandwidth, in ns.                                                    |
    | `tau`      | float            | Fitted preamplifier decay constant, in ns.                                                                  |
    | `rms`      | float            | Best-fit mean RMS across slices.                                                                            |
    | `angle`    | str              | Crystal-axis angle tag used for PSL waveform selection (e.g. `"000"`).                                       |
    | `aoe_data` | float (optional) | Max current amplitude of the data superpulse in the highest drift-time slice; present with diagnostic plots. |
    | `aoe_mc`   | float (optional) | Max current amplitude of the simulation superpulse in the highest drift-time slice; present with plots.      |

    Only `sigma` and `tau` are required by the consumer
    (`convolve_hpge_ideal_pulse_shape_lib`).

    Uses wildcards `runid` and `hpge_detector`.
    """
    message:
        "Extracting electronics model for detector {wildcards.hpge_detector} in {wildcards.runid}"
    input:
        superpulses=lambda wc: (
            (
                patterns.output_superpulses_filename(
                    config, build_per_runid=True, runid=wc.runid
                )
                if _build_per_runid
                else patterns.output_superpulses_filename(config)
            )
            if patterns.compute_superpulses(config, runid=wc.runid)
            else []
        ),
        ideal_psl=lambda wc: patterns.output_ideal_psl_filename(
            config,
            hpge_detector=wc.hpge_detector,
            hpge_voltage=smk_load_hpge_cache()[wc.runid][wc.hpge_detector][
                "operational_voltage_in_V"
            ],
        ),
    params:
        # track the current smoothing so the rule reruns when it changes
        _curr_mwa=smk_curr_mwa,
        # track the metadata values, read by the script and not listed above
        _elecmod=smk_simpars("geds.elecmod"),
        _elecmod_settings=get_par_settings(config, "elecmod"),
    output:
        pars_file=temp(patterns.output_elecmod_filename(config)),
        plot_file=patterns.plot_elecmod_filename(config),
        uniformity_plot_file=patterns.plot_superpulses_uniformity_filename(
            config, build_per_runid=True
        ),
    log:
        patterns.log_elecmod_filename(config),
    script:
        "../src/legendsimflow/scripts/extract_hpge_elec_response_model.py"


rule merge_electronics_model_pars:
    """Merge the HPGe electronics-response model parameters in a single file per `runid`.

    Collect the individual best-fit parameter files (one per detector) and
    write them into a single YAML file keyed by detector name.

    Uses wildcard `runid`.
    """
    message:
        "Merging electronics model parameters in {wildcards.runid}"
    input:
        lambda wc: aggregate.gen_list_of_elecmods(
            config, wc.runid, cache=smk_load_hpge_cache()
        ),
    params:
        # materialize the HPGe list here so the run: block can map file
        # indices back to detector names without calling back into the cache
        hpges=lambda wc: list(smk_load_hpge_cache()[wc.runid]),
    output:
        patterns.output_elecmod_merged_filename(config),
    run:
        import dbetto

        # NOTE: this is guaranteed to be sorted as in the input file list
        hpges = params.hpges

        out_dict = {}
        for i, f in enumerate(input):
            out_dict[hpges[i]] = dbetto.utils.load_dict(f)

        dbetto.utils.write_dict(out_dict, output[0])


rule extract_hpge_observables_models:
    """Extract and store on disk models of the HPGe observables for a run.

    Stores YAML files with a mapping between HPGe detectors and respective
    information to reconstruct:

    - the energy resolution as a function of energy;
    - the A/E resolution as a function of energy;

    as determined during energy calibration. This is done in a separate rule
    because the data production parameter database is large and we don't want
    to use a lot of memory in the `build_tier_hit` rule.

    **Design:** this rule is a *collection* step, not a *validation* step. It
    gathers what it can from l200data and ``simprod/config/pars/geds/eresmod/``;
    the output may be incomplete. Completeness is validated downstream in
    ``build_tier_hit``.

    :::{warning}
    The parameter database of the LEGEND-200 data production is found when the
    job runs and is not an input of this rule. The channel map of the run is
    read from the metadata and is not tracked either. After an update of
    either, force the rebuild with ``--forcerun extract_hpge_observables_models``.
    :::

    Uses wildcard `runid`.
    """
    message:
        "Extracting HPGe observables models for {wildcards.runid}"
    # NOTE: we don't list the file dependencies here because they are
    # dynamically generated, and that would slow down the DAG generation
    params:
        # tracks only the path of the data production, not the files read from
        # it (see the docstring)
        data_path=config.paths.get("l200data", None),
        _eresmod=smk_simpars("geds.eresmod"),
        _aoeresmod=smk_simpars("geds.aoeresmod"),
        _psdcuts=smk_simpars("geds.psdcuts"),
    output:
        eresmod_file=patterns.output_eresmod_filename(config),
        aoeresmod_file=patterns.output_aoeresmod_filename(config),
        psdcuts_file=patterns.output_psdcuts_filename(config),
    log:
        patterns.log_eresmod_filename(config),
    script:
        "../src/legendsimflow/scripts/pars/extract_hpge_observables_models.py"
