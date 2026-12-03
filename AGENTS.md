# AGENTS.md

## Project Overview

This repository hosts the workflow to run the Monte Carlo simulation pipeline
for the LEGEND experiment (often called "the Simflow"). Snakemake is used to
orchestrate routines based on the remage simulation ecosystem.

You can learn about the project from the markdown documentation source in
`docs/source/`:

- `index.md`: overview, key concepts
- `manual/meta.md`: configuration metadata, file naming conventions,
  partitioning
- `manual/setup.md`: install the software and main configuration file
- `manual/prod.md`: how to run the workflow
- `manual/sites.md`: computing site specific docs
- `manual/tips.md`: tips and tricks
- `developer.md`: developer guide (tests, new tier scripts, Numba cache warmup,
  Git workflow)

## Dependencies & Tooling

Python package. See `pyproject.toml` for dependencies and build config,
including Pixi configuration.

## Common Commands

- Install (dev): `uv pip install -e ".[all]"` — run once after cloning or after
  dependency changes
- Test: `pixi run test` — run all tests (Python + Julia) before committing;
  Python only: `pixi run test-python`; Julia only: `pixi run test-julia`; single
  Python test: `pytest tests/test_foo.py::test_bar`
- Lint/format: `pre-commit run --all-files` — run before committing; every
  commit must pass
- Build docs: `uv pip install -e ".[docs]"`, then `cd docs && make` — verify
  after any documentation change
- Other pixi tasks (`pixi task list`): `validate` (check the configuration and
  the LEGEND-200 data production), `dry` (`validate`, then a Snakemake dry run),
  `warmup` (compile the Numba caches), `snakemake` (`warmup`, then Snakemake),
  `tier-<name>` (run a tier script standalone)
- Note about `snakemake --touch`: the _only_ thing it does is to update the
  modification times of empty files

## Architecture

To understand the workflow, start with `workflow/Snakefile`, then follow the
imported modules under `workflow/rules/`.

- `workflow`: project source code
  - `src/legendsimflow`: Python package
    - `patterns.py`: filesystem paths used in Snakemake rules
    - `defaults.py`: defaults of the optional fields of the Simflow
      configuration file and of the settings files in the Simflow metadata
    - `aggregate.py`: functions to build list of files for the Simflow
    - `selections.py`: the event selections of the pdf tier, for simulations and
      LEGEND-200 data. Selection criteria are defined only here
    - `hpge_pars.py`/`spms_pars.py`: routines to compute the HPGe/SiPM
      parameters to be used in the `hit` and `opt` tiers, based on information
      from the LEGEND-200 data
    - `optics.py`: routines to build the SiPM photoelectron tables of the `opt`
      tier from an optical map or from tracked photons
    - `validate.py`: checks of the Simflow configuration against the LEGEND-200
      data production at `paths.l200data`
    - `scripts`: scripts directly used in Snakemake rules
      - `tier/`: scripts used to build the various tiers
      - `plots/`: scripts used to generate validation plots
      - `init-julia-env.jl`: initializes the Julia environment at first run
  - `src/LegendSimflow.jl`: Julia package used in the Simflow
    - `Project.toml`: Julia package manifest
    - `src/LegendSimflow.jl`: module entrypoint
    - `test/`: Julia package tests
  - `rules`: Snakemake modules imported by the main `Snakefile`. Rules belonging
    to each tier are organized in separate modules. The `aux.smk` module is used
    for other auxiliary rules.
  - `profiles`: Snakemake workflow profiles with common Snakemake CLI options
  - `Snakefile`: the main Snakefile
- `templates`: template Simflow configuration files that users copy and adapt
  when setting up a new production

## Language

Applies to code, documentation, docstrings, code comments, commit messages, PR
descriptions and issue comments. The audience is physicists, not software
engineers. Clarity first, brevity second: when they conflict, choose clarity.

- Plain language. Prefer the physics term to the CS term: "energy deposition",
  not "payload"; "detector table", not "data structure"
- Avoid CS jargon that has an everyday equivalent: leverage, instantiate,
  orchestrate, performant, seamless, robust, utilize, boilerplate. Say what
  happens to the data instead
- Plain words over inflated ones: "before", not "prior to"; "about", not "with
  regard to". Normal formal register is fine, the target is inflation
- An unavoidable technical term is introduced once, with a short definition in
  parentheses
- Short, direct sentences, active voice, present tense. Split sentences above
  ~30 words
- No filler: "it is worth noting", "in order to", chains of "additionally",
  "furthermore", "moreover". Do not close every section with a summary sentence
- Spell out units, coordinate conventions and physical assumptions. This is what
  a reader needs and the code cannot state it

## Testing

See [`tests/AGENTS.md`](tests/AGENTS.md).

## Linting

- Formatting/linting is enforced by pre-commit, hooks are listed in
  `.pre-commit-config.yaml`, while further configuration is in `pyproject.toml`

## Documentation

See [`docs/AGENTS.md`](docs/AGENTS.md) for documentation conventions, docstring
style, and Snakemake rule docstring conventions.

## Code Conventions

These apply also to test code style. See
[`workflow/AGENTS.md`](workflow/AGENTS.md).

## Git Workflow

- Commit style: Conventional Commits (https://www.conventionalcommits.org)
- AI assistance: follow [`AI_POLICY.md`](AI_POLICY.md). No AI co-authors; add
  the `Assisted-by: Generative AI` trailer; a PR opened by an agent starts with
  the review checkbox given there
- PRs require passing CI
- Make sure to include a concise description of the changes in a PR and link the
  relevant related PRs or issues.

## Boundaries

- **NEVER commit before `pre-commit run --all-files`, the relevant tests and the
  docs build pass.** Read the output and confirm success first. Skip a step only
  when the change cannot affect it (e.g. a pure comment, or a Markdown change
  outside `docs/source/`)
