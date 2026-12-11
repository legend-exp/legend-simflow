from __future__ import annotations

import lh5
import numpy as np
import pytest
from lgdo import Array, Table

from legendsimflow.exceptions import SimflowConfigError
from legendsimflow.partitioning import (
    entries_by_run,
    evt_files_by_job,
    partition_simstat,
    primaries_by_run,
    primaries_per_run,
    runid_by_period_and_run,
)


def test_partition_simstat_expected_dict():
    n_events = {"job_000": 10, "job_001": 10}
    n_events_part = {
        "l200-p03-r001-phy": 5,
        "l200-p03-r002-phy": 10,
        "l200-p03-r003-phy": 5,
    }
    runlist = list(n_events_part.keys())

    expected = {
        "job_000": {
            "l200-p03-r001-phy": [0, 4],
            "l200-p03-r002-phy": [5, 9],
        },
        "job_001": {
            "l200-p03-r002-phy": [0, 4],
            "l200-p03-r003-phy": [5, 9],
        },
    }

    assert partition_simstat(n_events, n_events_part, runlist) == expected


def test_partition_simstat_unsorted_runlist():
    n_events = {"job_000": 10, "job_001": 10}
    n_events_part = {
        "l200-p03-r001-phy": 5,
        "l200-p03-r002-phy": 10,
        "l200-p03-r003-phy": 5,
    }
    sorted_runlist = sorted(n_events_part.keys())
    reversed_runlist = list(reversed(sorted_runlist))

    assert partition_simstat(
        n_events, n_events_part, sorted_runlist
    ) == partition_simstat(n_events, n_events_part, reversed_runlist)


def test_partition_simstat_rejects_duplicate_runids():
    n_events = {"job_000": 10, "job_001": 10}
    n_events_part = {
        "l200-p03-r001-phy": 5,
        "l200-p03-r002-phy": 10,
        "l200-p03-r003-phy": 5,
    }
    # a duplicate would be visited twice and silently overwrite the first chunk
    runlist = [*n_events_part.keys(), "l200-p03-r002-phy"]

    with pytest.raises(ValueError, match="duplicate runids"):
        partition_simstat(n_events, n_events_part, runlist)


def test_primaries_per_run():
    # 10 / 3 each, the leftover primary goes to the first run
    livetimes = {"r1": 1.0, "r2": 1.0, "r3": 1.0}
    assert primaries_per_run(livetimes, 10) == {"r1": 4, "r2": 3, "r3": 3}
    assert primaries_per_run({"r1": 300.0, "r2": 100.0}, 1000) == {"r1": 750, "r2": 250}
    assert primaries_per_run({"r1": 1.0, "r2": 2.0}, 0) == {"r1": 0, "r2": 0}
    with pytest.raises(ValueError, match="zero"):
        primaries_per_run({"r1": 0.0}, 10)


def test_runid_by_period_and_run():
    runlist = ["l200-p03-r000-phy", "l200-p04-r001-phy"]
    assert runid_by_period_and_run(runlist) == {
        (3, 0): "l200-p03-r000-phy",
        (4, 1): "l200-p04-r001-phy",
    }
    with pytest.raises(SimflowConfigError, match="differ only by the data type"):
        runid_by_period_and_run(["l200-p03-r000-phy", "l200-p03-r000-ssc"])


def test_evt_files_by_job():
    partitions = {"job_0000": {}, "job_0001": {}}
    files = ["dir/x-job_0001-tier_evt.lh5", "dir/x-job_0000-tier_evt.lh5"]
    assert evt_files_by_job(files, partitions) == {
        "job_0001": files[0],
        "job_0000": files[1],
    }
    with pytest.raises(RuntimeError, match="no job number or the same"):
        evt_files_by_job(["dir/x-tier_evt.lh5"], partitions)
    with pytest.raises(RuntimeError, match="no job number or the same"):
        evt_files_by_job([files[0], "other/y-job_0001-tier_evt.lh5"], partitions)
    with pytest.raises(RuntimeError, match="the partition file of jobs"):
        evt_files_by_job(files[:1], partitions)


def test_primaries_by_run():
    partitions = {
        "job_0000": {"l200-p03-r000-phy": [0, 4], "l200-p03-r001-phy": [5, 9]},
        "job_0001": {"l200-p03-r001-phy": [0, 9]},
    }
    assert primaries_by_run(partitions) == {
        "l200-p03-r000-phy": 5,
        "l200-p03-r001-phy": 15,
    }


def test_entries_by_run(tmp_path):
    # two jobs concatenated: runs 0, 1 in the first job and run 1 in the second
    run = np.array([0, 0, 0, 1, 1, 1, 1, 1, 1], dtype=float)
    trigger = Table(col_dict={"period": Array(np.full(9, 3.0)), "run": Array(run)})
    lh5.write(Table(col_dict={"trigger": trigger}), "evt", tmp_path / "cvt.lh5")

    n_entries = {"l200-p03-r000-phy": 2, "l200-p03-r001-phy": 4}
    entries = entries_by_run(tmp_path / "cvt.lh5", n_entries, buffer_len=4)
    assert entries == [0, 1, 3, 4, 5, 6]

    n_entries = {"l200-p03-r000-phy": 10, "l200-p03-r001-phy": 10}
    assert entries_by_run(tmp_path / "cvt.lh5", n_entries) == list(range(9))


def test_entries_by_run_skips_events_without_run(tmp_path, caplog):
    run = np.array([0, np.nan, 0, 1])
    trigger = Table(col_dict={"period": Array(np.full(4, 3.0)), "run": Array(run)})
    lh5.write(Table(col_dict={"trigger": trigger}), "evt", tmp_path / "cvt.lh5")

    n_entries = {"l200-p03-r000-phy": 10, "l200-p03-r001-phy": 10}
    assert entries_by_run(tmp_path / "cvt.lh5", n_entries) == [0, 2, 3]
    assert "1 events" in caplog.text
