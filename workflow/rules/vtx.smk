import snakemake.io

from legendsimflow import metadata as mutils
from legendsimflow import patterns
from legendsimflow import utils


def smk_build_tier_vtx_shell_cmd(wildcards, input, output):
    """Generate the `build_tier_vtx` Snakemake rule command line."""
    n_events = mutils.get_simconfig(config, "stp", wildcards.simid, "primaries_per_job")

    # expand the wildcards contained in the vtx-generation command provided by the user
    return snakemake.io.expand(
        mutils.get_vtx_simconfig(config, wildcards.simid).command,
        GDML_FILE=input.geom,
        OUTPUT_FILE=output,
        N_EVENTS=n_events,
        SEED=utils.string_to_remage_seed(str(output), seed=config.simflow_rng_seed),
    )


rule build_tier_vtx:
    """Run a single simulation job for the `vtx` tier.

    Run the user-defined vertex generation command from `vtx_simconfig.yaml`,
    templating it with the geometry file path, output file path, and number of
    events.

    Uses wildcards `simid` and `jobid`.
    """
    message:
        "Producing output file for job vtx.{wildcards.simid}.{wildcards.jobid}"
    input:
        geom=patterns.geom_gdml_filename(config, tier="stp"),
    params:
        # NOTE: a change in the simconfig command will be detected by Snakemake
        cmd=smk_build_tier_vtx_shell_cmd,
    output:
        patterns.output_simjob_filename(config, tier="vtx"),
    log:
        patterns.log_filename(config, tier="vtx"),
    benchmark:
        patterns.benchmark_filename(config, tier="vtx")
    shell:
        "{params.cmd} &> {log}"
