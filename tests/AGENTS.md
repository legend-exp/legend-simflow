# AGENTS.md — Testing

Python tests are stored in `tests/` and managed with Pytest. Julia tests are in
`workflow/src/LegendSimflow.jl/test/`. Run all tests with `pixi run test`.

- Run pytest outside any sandbox that blocks writes to `~/.cache`: Snakemake
  (`test_dag.py`, `test_workflow.py`) writes its source cache there, and the
  tests fail with `OSError: Read-only file system`
- The autouse fixtures fetch legend-testdata from GitHub: allow network access
  to `github.com`

- `conftest.py`: fixtures to create mock configuration objects required to test
  package units
- `test_workflow.py`: integration Snakemake testing of the workflow with a dummy
  production (configured in `tests/dummyprod`) that can be tested in CI
- `scripts/`: tests for the tier scripts in
  `workflow/src/legendsimflow/scripts/`, exercising their standalone CLI
  entrypoints
- `l200data/`: test data for the LEGEND-200 data production

## Test data

The metadata comes from two places:

- `tests/dummyprod/inputs/`: a standalone metadata instance (hardware detector
  specs, channelmaps, datasets, simflow configuration) committed directly to
  this repository. It serves the **unit tests** and the tier-script tests.
- the mock `legend-metadata` and `legend1000-metadata` in
  [legend-testdata](https://github.com/legend-exp/legend-testdata), fetched by
  `legendtestdata`. They hold the hardware and the datasets of the **full-chain
  workflow tests**.

The `dummyprod_testdata` fixture assembles what these tests read, in
`tests/dummyprod/legend-metadata` and `tests/dummyprod/legend1000-metadata`: the
hardware and datasets above, next to the `simprod` configuration committed here,
which changes far more often. `legend-pygeom-l200` builds the geometry from it:
in `p03`, two strings of four germanium channels, every one of them the test
ICPC `V99999Z`, surrounded by the fiber shroud and its 58 SiPM channels. Only
`V00001A` and `V00001B` are `on`, so only those two are modelled. The test
simulates both the pulse shape discrimination and the optics. The `p13` run
`r003` (data type `aph`) holds the 58 SiPM channels alone, no germanium
detectors.

`legend-pygeom-l1000` builds the LEGEND-1000 array from the `raw_config` in
`geom/l1000dsg01-geom-config.yaml`: one string with two germanium channels,
`V00101Z` and `V00102Z`, and three SiPM modules, `S0101T`/`S0101B` to
`S0103T`/`S0103B`. The channel names come from this configuration. The mock
`legend1000-metadata` holds only the default records (`V99999Z`, `S9999Z`,
`PMT9999`): pylegendmeta derives the records, statuses and operational voltages
of all channels from them, and `write_l1000_hpge_metadata` writes the germanium
records for the pulse-shape simulation. Both germanium detectors are copies of
`V99999Z`, and both are modelled. The PMT channel names are in the channel list,
but the default detail level does not build the PMTs. The optics use the
combined map (`optmap_per_sipm: false`) of the LEGEND-200 dummy optical map.

`legend-pygeom-hades` builds the HADES test stand from the mock `hades-metadata`
of legend-testdata, linked as `tests/dummyprod/hades-metadata` and passed
through the `HADES_METADATA` environment variable: the test ICPC `V99001A` in
its cryostat on a static table, inside the lead castle, with a source on top.
The run named by `run_key` in the simconfig sets detector, table and source
position. The germanium record of `V99001A` is in the mock `legend-metadata`.

The dummy production uses five experiments:

- `legend`: a generic experiment name used for unit tests and DAG-building
  tests; its runlist contains real p02 run IDs but is not intended to run an
  actual production
- `l200cfg01`: the LEGEND-200 experiment. `test_l200_workflow` runs it in CI on
  the mock metadata
- `l200cfg06`: the LEGEND-200 experiment with the LAr instrumentation alone, on
  `l200-p13-r003-aph` with `skip_hit: true`. `test_l200_lar_workflow` runs it in
  CI on the mock metadata
- `l1000dsg01`: the LEGEND-1000 experiment
  (`metadata_repo: legend1000-metadata`). `test_l1000_workflow` runs it in CI on
  the mock metadata
- `hades`: the HADES test stand, `stp` tier only. `test_hades_workflow` runs it
  in CI on the mock `hades-metadata`

`legend_testdata` (from `legendtestdata`) is still available as a pytest fixture
for tests that require LH5 data files or other binary assets from the testdata
repository (e.g. `test_reboost.py`, `test_hpge_pars.py`).

Large binary files that the unit-test configs reference (e.g. optical maps) are
**gitignored** and populated at the start of every test session by the
`dummyprod_optmap` autouse fixture in `conftest.py`, which copies them from
`legend_testdata`. Do not commit empty placeholder files for these assets. The
full-chain config reads them straight from the linked testdata instead.

`tests/scripts/conftest.py` is distinct from `tests/conftest.py`. It contains
session-scoped integration fixtures that build the full vtx→cvt pipeline step by
step and cache the outputs for the duration of the test session. The fixtures
are shared across all tests under `tests/scripts/`: `legend_gdml_path`,
`legend_stp_path`, `legend_dtmap_path`, `legend_opt_path`, `legend_hit_path`,
`legend_evt_path`, `legend_cvt_path`.

They run on the same geometry and metadata as the full-chain test: the mock
array built by `legend-pygeom-l200`. The `legend_dtmap_path` fixture writes the
drift time maps legend-testdata ships for `V99999Z` under the names of the
modelled detectors, so the Julia script does not need to run during unit tests.

## DAG tests (`test_dag.py`)

Assert on the resolved DAG structure (via `dag.jobs`, not run logs); no
remage/NERSC, run in the default suite. Builds use the **touch** executor on a
throwaway output dir, not a dry run: touch marks the `cache_modelable_hpges`
checkpoint complete, so `smk_load_hpge_cache` falls back to metadata and the
per-detector rules downstream of it (PSL / drift-time map builds) expand (a dry
run leaves them unresolved); the throwaway dir keeps placeholders out of the
real `generated*` dirs.

- `test_dag` / `test_dag_simlist`: full DAG resolves; a simlist target schedules
  the PSD-gated drift-time map plots.
- `test_make_steps_selects_tiers`: `make_steps` selects which tier rules enter
  the DAG (tiers are decoupled, e.g. hit without opt).
- `test_simulate_psd[_with_psl]_toggles_*`: the hit-tier `simulate_psd_with_psl`
  / `simulate_psd` settings (edited in a temp metadata copy) add/remove exactly
  the PSL / drift-time-map rules; guards the YAML-to-DAG wiring the dead
  `has_detailed_psd` key broke. The PSL switch is tested for both `l200cfg01`
  and `l1000dsg01`.
- `test_par_step_builds_all_hit_pars`: with PSD and PSL on, adding `hit` to a
  par-only `make_steps` adds only `hit` tier rules.
- `test_l1000_dag`: the LEGEND-1000 DAG resolves on the mock
  `legend1000-metadata`, with the PSD chains of both modelled detectors on the
  germanium records written by `write_l1000_hpge_metadata`, and without the
  LEGEND-200-only HPGe mass plot.
- `test_tune_hpge_impurities_builds_tuning_chain`: with
  `tune_hpge_impurities_on_data` on, the impurity-fit target resolves the whole
  tuning chain. Targets the fit rule directly (`dag_rule_names(targets=...)`):
  `all` reaches it only via the `par` step, which needs single-run simids.
- `test_skip_{opt,hit}_drops_*` / `..._mutually_exclusive`: the evt-tier
  `skip_opt` / `skip_hit` switches drop the opt / hit jobs (negative case: the
  same `make_steps` is unsatisfiable without the switch); both-skip is rejected
  at build time. `test_skip_hit_needs_no_hit_settings`: `skip_hit` also drops
  the HPGe `par` rules.
- `test_l200_lar_dag`: the `l200cfg06` DAG resolves without hit and HPGe rules.
- `test_dag_with_run_without_hpges`: the SiPM-only `p13` channel map of the
  unit-test metadata next to a `p02` run; the modelable-HPGe cache lists the run
  with no detectors.
- Rerun tests (`recorded_prod`): real local run in a throwaway workdir; patched
  `local.Executor.run_single_job` runs only the cache rules, other jobs touch
  outputs. Assert which jobs rerun after metadata edits + forced cache rebuild

## Full-chain tests (`test_workflow.py`)

- Each test uses a separate output directory and a separate `experiment` to
  avoid Snakemake cache cross-contamination.
- Remember: the `legend` experiment name is reserved for generic unit tests.
- The metadata directory for the experiment to be tested is taken from
  `legend-testdata` (through `pylegendtestdata`), inside `data/metadata`. To
  test changes to it before they are merged, point `LEGEND_TESTDATA` at a clone
  of legend-testdata and pin the commit in `conftest.py`.
- The `legend-metadata/inputs/simprod/config` module is instead stored here, in
  `dummyprod/inputs/simprod/config`. It contains metadata for all tested
  experiments. This part of the metadata stays here because it changes
  frequently, and we want to avoid having to change `legend-testdata` every
  time.
- The `simprod/config` module is injected in the mock test metadata folder taken
  from `legend-testdata`.
- During test execution, Snakemake tracks which targets are up-to-date, so there
  is no need to clean the generated directory when only a higher tier fails. A
  full clean is advisable once in a while to verify the pipeline works
  end-to-end from scratch.

Current full-chain tests:

1. **`test_l200_workflow`** (`needs_remage`) — runs vtx→pdf with real remage on
   the mock `legend-metadata`, experiment `l200cfg01`; runs in CI. **Requires
   pixi** (remage is only in the pixi environment):
   `pixi run -e test test-l200-workflow`.
2. **`test_l1000_workflow`** (`needs_remage`) — runs vtx→pdf with real remage on
   the mock `legend1000-metadata`, experiment `l1000dsg01`; runs in CI:
   `pixi run -e test test-l1000-workflow`.
3. **`test_l200_lar_workflow`** (`needs_remage`) — runs vtx→cvt with real remage
   on `l200-p13-r003-aph` of the mock `legend-metadata` (no HPGe detectors),
   experiment `l200cfg06`; runs in CI:
   `pixi run -e test test-l200-lar-workflow`.
4. **`test_hades_workflow`** (`needs_remage`) — runs the stp tier with real
   remage on a Ba-133 run of the mock `hades-metadata`, experiment `hades`; runs
   in CI: `pixi run -e test test-hades-workflow`.
