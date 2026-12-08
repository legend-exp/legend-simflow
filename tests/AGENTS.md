# AGENTS.md — Testing

- Python tests in `tests/` (pytest), Julia tests in
  `workflow/src/LegendSimflow.jl/test/`. `pixi run test` runs both
- Plain `pytest` skips tests marked `needs_remage` or `needs_julia` (`addopts`
  in `pyproject.toml`)
- Run pytest outside any sandbox that blocks writes to `~/.cache`: Snakemake
  (`test_dag.py`, `test_workflow.py`) writes its source cache there, and the
  tests fail with `OSError: Read-only file system`
- The autouse fixtures fetch legend-testdata from GitHub: allow network access
  to `github.com`
- `conftest.py`: fixtures that build mock configuration objects for unit tests
- `test_dag.py`: DAG tests, see below
- `test_workflow.py`: full-chain Snakemake tests on the dummy production in
  `tests/dummyprod`
- `scripts/`: tests of the scripts in `workflow/src/legendsimflow/scripts/`,
  through their command-line entry points
- `l200data/`: test data for the LEGEND-200 data production

## Test metadata

- `tests/dummyprod/inputs/`: standalone metadata (hardware, channel maps,
  datasets, Simflow configuration) committed here. Used by unit and script tests
- Mock `legend-metadata`, `legend1000-metadata` and `hades-metadata` in
  [legend-testdata](https://github.com/legend-exp/legend-testdata)
  (`data/metadata`), fetched by `legendtestdata`: hardware and datasets of the
  full-chain tests. To test changes there before they are merged, point
  `LEGEND_TESTDATA` at a clone and pin the commit in `conftest.py`
- `simprod/config` of all tested experiments is committed here, in
  `tests/dummyprod/inputs/simprod/config`, because it changes often. The
  `dummyprod_testdata` fixture puts it next to the testdata hardware and
  datasets, in `tests/dummyprod/legend-metadata`,
  `tests/dummyprod/legend1000-metadata` and `tests/dummyprod/hades-metadata`
- Large binary files referenced by the unit-test configs (e.g. optical maps) are
  gitignored. The autouse fixture `dummyprod_optmap` copies them from
  `legend_testdata` at the start of the session. Do not commit placeholder
  files. The full-chain configs read them directly from the testdata
- `legend_testdata` fixture: LH5 files and other binary assets (e.g. in
  `test_reboost.py`, `test_hpge_pars.py`)

## Experiments of the dummy production

Each full-chain test has its own experiment and output folder, so Snakemake
caches do not mix. Full-chain tests need remage, which is only in the pixi
environment: run them with `pixi run -e test <task>`. They all run in CI.

- `legend`: reserved for unit and DAG tests. Its run list holds real `p02` runs
  but it does not run a real production
- `l200cfg01` (`test_l200_workflow`, vtx→pdf, task `test-l200-workflow`):
  `legend-pygeom-l200` on mock `legend-metadata`. In `p03`, two strings of four
  HPGe channels, all the test ICPC `V99999Z`, inside the fiber shroud with its
  58 SiPM channels. Only `V00001A` and `V00001B` are `on`, so only these two are
  modelled. Simulates pulse-shape discrimination and optics
- `l200cfg06` (`test_l200_lar_workflow`, vtx→cvt, task
  `test-l200-lar-workflow`): LAr instrumentation alone, on `l200-p13-r003-aph`
  (the 58 SiPM channels, no HPGe detectors), with `skip_hit: true`
- `l1000dsg01` (`test_l1000_workflow`, vtx→pdf, task `test-l1000-workflow`,
  `metadata_repo: legend1000-metadata`):
  - `legend-pygeom-l1000` builds one string from the `raw_config` in
    `geom/l1000dsg01-geom-config.yaml`: HPGe `V00101Z` and `V00102Z` (copies of
    `V99999Z`, both modelled), SiPM modules `S0101T`/`S0101B` to
    `S0103T`/`S0103B`. Channel names come from this file
  - The mock metadata holds only the default records (`V99999Z`, `S9999Z`,
    `PMT9999`). pylegendmeta derives records, statuses and operational voltages
    of all channels from them. `write_l1000_hpge_metadata` writes the HPGe
    records for the pulse-shape simulation
  - PMTs are in the channel list but not built at the default detail level
  - Optics use the combined map (`optmap_per_sipm: false`) of the LEGEND-200
    dummy optical map
- `hades` (`test_hades_workflow`, `stp` tier only, task `test-hades-workflow`):
  `legend-pygeom-hades` on mock `hades-metadata`
  (`metadata_repo: hades-metadata`). The test ICPC `V99001A` in its cryostat on
  a static table, inside the lead castle, with a source on top. The run named by
  `run_key` in the simconfig (Ba-133) sets detector, table and source position.
  The HPGe record of `V99001A` is in mock `legend-metadata`, linked as
  `hardware/detectors` of `tests/dummyprod/hades-metadata`

Snakemake tracks which outputs are up to date: when only a later tier fails,
there is no need to clean the output folder. Clean it fully once in a while to
check the whole chain from scratch.

## Script tests (`tests/scripts/`)

- `tests/scripts/conftest.py` (separate from `tests/conftest.py`):
  session-scoped fixtures that build the vtx→cvt chain step by step and keep the
  outputs for the session: `legend_gdml_path`, `legend_stp_path`,
  `legend_dtmap_path`, `legend_opt_path`, `legend_hit_path`, `legend_evt_path`,
  `legend_cvt_path`
- Same geometry and metadata as `l200cfg01`. `legend_dtmap_path` writes the
  drift-time maps of `V99999Z` from the testdata under the names of the modelled
  detectors, so the Julia script does not run in unit tests

## DAG tests (`test_dag.py`)

- Assert on the resolved DAG (`dag.jobs`, `dag_rule_names`), not on run logs. No
  remage or NERSC; part of the default suite
- Build with the touch executor in a throwaway output folder, not a dry run.
  Touch marks the `cache_modelable_hpges` checkpoint complete, so
  `smk_load_hpge_cache` falls back to metadata and the per-detector rules after
  it (PSL, drift-time maps) expand. A dry run leaves them unresolved. The
  throwaway folder keeps placeholder files out of the real `generated*` folders
- Give each setting that adds or removes rules (e.g. `simulate_psd`,
  `simulate_psd_with_psl`, `skip_opt`, `skip_hit`,
  `tune_hpge_impurities_on_data`) a toggle test: edit it in a temporary copy of
  the metadata and assert exactly which rules appear or disappear. Add a
  negative case where possible (e.g. the same `make_steps` cannot be satisfied
  without the switch)
- When `all` reaches a rule only under extra conditions, target that rule
  directly with `dag_rule_names(targets=...)`. Example: the impurity fit, which
  `all` reaches only through the `par` step, which needs single-run simids
- Rerun tests (`recorded_prod` fixture): real local run in a throwaway folder. A
  patched `local.Executor.run_single_job` runs only the cache rules and touches
  all other outputs. The tests assert which jobs rerun after metadata edits and
  a forced cache rebuild
