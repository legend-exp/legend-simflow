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

"""Rules to build the `stp` tier."""

from pathlib import Path

from legendsimflow import aggregate, commands, geometry, utils, patterns
from legendsimflow import metadata as mutils
import dbetto


rule gen_all_tier_stp:
    """Build the entire `stp` tier."""
    input:
        aggregate.gen_list_of_all_plots_outputs(config, tier="stp"),
        aggregate.gen_list_of_all_simid_outputs(config, tier="stp"),


# NOTE: the geometry rules below intentionally live in stp.smk rather than a
# shared module. The geometry must always be produced as part of an stp tier
# production — upper tiers (vtx, hit, opt, ...) are required to take the
# geometry from an existing stp production and must never build their own.
rule gen_geom_config:
    """Write a geometry configuration file for the experiment's geometry generator.

    Start from the template/default geometry configuration file and eventually
    add extra configuration options in case requested in `simconfig.yaml`
    through the `geom_config_extra` field.

    Uses wildcards `tier` and `simid`.
    """
    message:
        "Generating geometry configuration for {wildcards.tier}.{wildcards.simid}"
    input:
        patterns.geom_template_config_filename(config),
    params:
        # make this rule dependent on the actual simconfig block
        _simconfig_hash=lambda wc: mutils.smk_hash_simconfig(
            config, wc, "geom_config_extra"
        ),
    output:
        patterns.geom_config_filename(config),
    run:
        gconfig = dbetto.utils.load_dict(input[0])
        # expand $_ to the directory holding the template, as dbetto does
        dbetto.Props.subst_vars(
            gconfig, var_values={"_": Path(input[0]).parent.resolve()}
        )

        sconfig = mutils.get_simconfig(
            config, tier=wildcards.tier, simid=wildcards.simid
        )

        if "geom_config_extra" in sconfig:
            gconfig |= sconfig.geom_config_extra.to_dict()

        dbetto.utils.write_dict(gconfig, output[0])


rule build_geom_gdml:
    """Build a concrete geometry GDML file with the experiment's geometry generator.

    Run the command according to its specified executable to convert the geometry
    configuration file into a GDML file.

    :::{warning}
    The geometry generator reads the metadata (e.g. the detector geometries),
    which is not tracked. After a change, force the rebuild with
    ``--forcerun build_geom_gdml``.
    :::

    Uses wildcards `tier` and `simid`.
    """
    message:
        "Building GDML geometry for {wildcards.tier}.{wildcards.simid}"
    input:
        rules.gen_geom_config.output,
    params:
        executable=dbetto.utils.load_dict(
            patterns.geom_template_config_filename(config)
        )["executable"],
    output:
        patterns.geom_gdml_filename(config),
    log:
        patterns.geom_log_filename(config),
    shell:
        "LEGEND_METADATA={config.paths.metadata} "
        "LEGEND1000_METADATA={config.paths.metadata} "
        "HADES_METADATA={config.paths.metadata} "
        "{params.executable} --verbose --config {input} -- {output} &> {log}"


rule gen_remage_macro:
    """Write the remage macro file for a `stp` tier simulation to disk.

    Renders the macro template for the given `simid` using
    {func}`legendsimflow.commands.make_remage_macro` and writes it to the
    canonical macro path under ``generated/macros/``.

    :::{warning}
    The `~defines:` entries of the generators and confinements and the
    `product` of a `~vertices:` generator are not tracked. After a change,
    force the rebuild with ``--forcerun gen_remage_macro``.
    :::

    Uses wildcard `simid`.
    """
    message:
        "Generating remage macro for stp.{wildcards.simid}"
    input:
        geom=patterns.geom_gdml_filename(config, tier="stp"),
        template=lambda wc: mutils.get_simconfig(
            config, "stp", simid=wc.simid, field="template"
        ),
    params:
        # make this rule dependent on the actual simconfig block it is very
        # important here to ignore the simconfig fields that, if updated,
        # should not trigger re-creation of existing files. we ignore then
        # `number_of_jobs` and `primaries_per_job`. Bonus: we ignore
        # `geom_config_extra` because that dependency is already tracked by
        # `input.geom`.
        _simconfig_hash=lambda wc: mutils.smk_hash_simconfig(
            config,
            wc,
            tier="stp",
            ignore=["geom_config_extra", "number_of_jobs", "primaries_per_job"],
        ),
    output:
        patterns.input_simjob_filename(config, tier="stp"),
    run:
        commands.make_remage_macro(config, wildcards.simid, tier="stp", geom=input.geom)


def smk_remage_run(wildcards, input, output, threads):
    """Generate the remage command line for use in Snakemake rules."""
    return commands.remage_run(
        config,
        wildcards.simid,
        jobid=wildcards.jobid,
        tier="stp",
        geom=input.geom,
        output=output,
        procs=threads,
        macro_free=False,
    )


rule build_tier_stp:
    """Run a single simulation job for the `stp` tier.

    Invoke _remage_ using the macro generated by
    {func}`legendsimflow.commands.make_remage_macro` from `simconfig.yaml`.

    Uses wildcards `simid` and `jobid`.
    """
    message:
        "Producing output file for job stp.{wildcards.simid}.{wildcards.jobid}"
    input:
        verfile=lambda wc: patterns.vtx_filename_for_stp(config, wc.simid),
        geom=patterns.geom_gdml_filename(config, tier="stp"),
        macro=rules.gen_remage_macro.output,
    params:
        # cmd already embeds N_EVENTS=<value> literally (accounting for the
        # benchmark override), so Snakemake detects reruns from both
        # primaries_per_job and benchmark.n_primaries changes via cmd alone.
        cmd=smk_remage_run,
    output:
        patterns.output_simjob_filename(config, tier="stp"),
    log:
        patterns.log_filename(config, tier="stp"),
    benchmark:
        patterns.benchmark_filename(config, tier="stp")
    threads: 1
    shell:
        # NOTE: since this can be a chain of commands, let's wrap it in {} to
        # make sure that all stderr/stdout is properly redirected to the log
        # file
        "{{ {params.cmd}; }} &> {log}"


rule plot_tier_stp_vertices:
    """Produce plots of the primary event vertices of tier `stp`.

    Only the first file of the simulation (i.e. job ID 0) is used. The rule
    is given a high priority to make sure that the plot is produced early. The
    maximum number of plotted events is set in the plotting script.

    Uses wildcard `simid`.
    """
    input:
        patterns.output_simjob_filename(config, tier="stp", jobid="0000"),
    output:
        patterns.plot_tier_stp_vertices_filename(config),
    priority: 100  # prioritize producing the needed input files over the others
    script:
        "../src/legendsimflow/scripts/plots/tier_stp_vertices.py"


rule plot_geom_rendering:
    """Produce a rendering of the geometry."""
    input:
        patterns.geom_config_filename(config, tier="stp"),
    output:
        patterns.plot_geom_rendering_filename(config),
    run:
        geometry.render_geometry(config, dbetto.utils.load_dict(input[0]), output[0])


rule plot_geom_hpge_mass:
    """Produce a plot of the HPGe mass of the geometry."""
    input:
        patterns.geom_config_filename(config, tier="stp"),
    output:
        patterns.plot_geom_hpge_mass_filename(config),
    run:
        geometry.make_hpge_mass_plot(
            config, dbetto.utils.load_dict(input[0]), output[0]
        )
