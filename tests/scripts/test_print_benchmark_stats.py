from __future__ import annotations

import runpy
from pathlib import Path
from types import SimpleNamespace

import yaml
from snakemake.iocontainers import InputFiles

import legendsimflow

script = Path(legendsimflow.__file__).parent / "scripts/print_benchmark_stats.py"


def test_job_speed_is_sum_over_processes(fresh_config, tmp_path):
    config = fresh_config
    config.paths.log = tmp_path / "log"
    config.paths.benchmarks = tmp_path / "benchmarks"

    stats = (
        "[Summary -> Stats: run time was 0 days, 0 hours, 1 minutes and 0 seconds\n"
        "[Summary -> Stats: average event processing time was "
        "0.01 seconds/event = 100 events/second\n"
    )
    for simid, n_procs in {"birds_nest_K40": 1, "pen_plates_Ra224_to_Pb208": 4}.items():
        logdir = tmp_path / "log/benchmark/stp" / simid
        logdir.mkdir(parents=True)
        for job in range(2):
            (logdir / f"job_{job}.log").write_text(stats * n_procs)

    smk = SimpleNamespace(config=config, input=InputFiles())
    runpy.run_path(str(script), init_globals={"snakemake": smk})

    out = yaml.safe_load((tmp_path / "benchmarks/generated-simconfig.yaml").read_text())
    assert out["birds_nest_K40"]["primaries_per_job"] == 350_000
    # 4 x 100 events/s for 1 h, rounded down
    assert out["pen_plates_Ra224_to_Pb208"]["primaries_per_job"] == 1_000_000
