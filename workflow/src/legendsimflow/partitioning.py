# Copyright (C) 2025 Luigi Pertoldi <gipert@pm.me>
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
from __future__ import annotations

import logging
import math
import re
from collections import Counter
from collections.abc import Iterable, Mapping
from pathlib import Path

import numpy as np
from lh5 import LH5Iterator

from .exceptions import SimflowConfigError
from .metadata import parse_runid

log = logging.getLogger(__name__)


def partition_simstat(
    n_events: Mapping[str, int],
    n_events_part: Mapping[str, int],
    runlist: Iterable[str],
) -> dict[str, dict[str, list[int]]]:
    """Partition the simulation event statistics according to run livetime.

    Returns the following dictionary:

    .. code-block:: yaml

       job_000:
         l200-p03-r001-phy: [0, 300]  # interval includes its edges
         l200-p03-r002-phy: [301, 456]
       job_001:
         l200-p03-r002-phy: [0, 200]
         l200-p03-r003-phy: [201, 156]
       ...

    where the number of events of each job is partitioned in runs, such that
    the global event partitioning in `n_events_part` is respected.

    Parameters
    ----------
    n_events
        mapping of number of simulation events and simulation job.

        .. code-block:: yaml

           job_0000: 5000
           job_0001: 7000
           ...

    n_events_part
        mapping of fraction of total number of simulation events (summed over
        all jobs) per considered run, with weights equal to the run livetime
        fraction.

        .. code-block:: yaml

           l200-p03-r001-phy: 300
           l200-p03-r002-phy: 456
           ...
           l200-<...>: tot_n_events

    runlist
        list of runs in the form ``<experiment>-<period>-<run>-<datatype>``.
        Must not contain duplicates.

    Raises
    ------
    ValueError
        if `runlist` contains duplicate runids.
    """
    # sort runids to guarantee sequential partitioning
    runlist = sorted(runlist)

    # a duplicated runid would be visited twice in the inner loop below and the
    # second chunk would silently overwrite the first one in job_partitions
    duplicates = sorted(r for r, n in Counter(runlist).items() if n > 1)
    if duplicates:
        msg = f"runlist contains duplicate runids: {duplicates}"
        raise ValueError(msg)

    # remaining events per run to allocate across jobs
    remaining_run_events = dict(n_events_part)

    # job -> run -> [start, end]
    job_partitions: dict[str, dict[str, list[int]]] = {}

    for job_id, job_nevents in n_events.items():
        job_remaining = job_nevents
        start = 0
        job_partitions[job_id] = {}

        for run in runlist:
            # if we have consumed all events from this job, let's move to the next
            if job_remaining <= 0:
                break

            # how many events do we still need to consume from this partition?
            run_remaining = remaining_run_events[run]
            if run_remaining <= 0:
                continue

            # consume all events needed for this run or all remaining events from the job
            take = min(job_remaining, run_remaining)
            # register the chunk
            job_partitions[job_id][run] = [start, start + take - 1]  # [start, end]
            # prepare for the next iteration
            start += take
            job_remaining -= take
            remaining_run_events[run] -= take

        if job_remaining != 0:
            msg = (
                f"could not allocate all events in {job_id}: {job_remaining} left over"
            )
            raise RuntimeError(msg)

    # sanity: all run quotas should be exhausted
    unassigned = {r: n for r, n in remaining_run_events.items() if n != 0}
    if unassigned:
        msg = f"unassigned events left in runs: {unassigned}"
        raise RuntimeError(msg)

    return job_partitions


def primaries_per_run(
    livetimes: Mapping[str, float], n_primaries: int
) -> dict[str, int]:
    """Share the simulated primaries among runs in proportion to their livetime.

    The shares are rounded to integers with the largest-remainder method, so
    that they sum to `n_primaries`. Ties go to the run that comes first in
    alphabetical order.

    Parameters
    ----------
    livetimes
        livetime of each run, in any unit.
    n_primaries
        the number of simulated primaries of all the jobs.
    """
    total = sum(livetimes.values())
    if total <= 0:
        msg = f"total livetime of runs {sorted(livetimes)} is zero"
        raise ValueError(msg)

    exact = {run: n_primaries * t / total for run, t in livetimes.items()}
    shares = {run: math.floor(x) for run, x in exact.items()}
    n_left = n_primaries - sum(shares.values())
    by_remainder = sorted(exact, key=lambda run: (shares[run] - exact[run], run))
    for run in by_remainder[:n_left]:
        shares[run] += 1
    return shares


def runid_by_period_and_run(runlist: Iterable[str]) -> dict[tuple[int, int], str]:
    """Map the (period, run) numbers of the runs in `runlist` to their run ID.

    The `evt` tier stores only the period and run of each event, so two runs
    that differ only by the data type cannot be told apart: this is an error.
    """
    runid_of = {}
    for runid in runlist:
        key = parse_runid(runid)[1:3]
        if key in runid_of:
            msg = (
                f"{runid_of[key]} and {runid} differ only by the data type, "
                "their events cannot be told apart in the evt tier"
            )
            raise SimflowConfigError(msg)
        runid_of[key] = runid
    return runid_of


def evt_files_by_job(
    evt_files: Iterable[str | Path], partitions: Mapping[str, Mapping]
) -> dict[str, str]:
    """Map the jobs of a simulation (``job_<number>``) to their `evt` tier file.

    The job is read from the file name. The files must be those of the jobs
    in `partitions`, the partition file of the simulation (see
    :func:`partition_simstat`), one each.
    """
    by_job = {}
    for f in evt_files:
        m = re.search(r"job_\d+", Path(f).name)
        if m is None or m.group() in by_job:
            msg = f"{f} has no job number or the same as another evt file"
            raise RuntimeError(msg)
        by_job[m.group()] = str(f)
    if set(by_job) != set(partitions):
        msg = (
            f"the evt files are of jobs {sorted(by_job)}, "
            f"the partition file of jobs {sorted(partitions)}"
        )
        raise RuntimeError(msg)
    return by_job


def primaries_by_run(partitions: Mapping[str, Mapping]) -> dict[str, int]:
    """Number of simulated primaries of each run, summed over the jobs of the partition file."""
    n = Counter()
    for runs in partitions.values():
        for runid, (start, end) in runs.items():
            n[runid] += end - start + 1
    return dict(n)


def entries_by_run(
    lh5_file: str | Path, n_entries: Mapping[str, int], buffer_len: str = "100*MB"
) -> list[int]:
    """Indices of the first `n_entries[runid]` events of each run in an `evt` table.

    The run of each event is read from the ``trigger/period`` and
    ``trigger/run`` fields of the ``evt`` table in `lh5_file`. Events without
    a run (NaN, in `evt` files of older versions) are left out, with a warning.
    The indices are sorted Python integers, as ``entry_list`` of
    :class:`~lh5.io.iterator.LH5Iterator` requires.
    """
    runid_of = runid_by_period_and_run(n_entries)
    left = dict(n_entries)
    entries, offset, n_no_run = [], 0, 0
    for chunk in LH5Iterator(
        str(lh5_file),
        "evt",
        buffer_len=buffer_len,
        field_mask=["trigger/period", "trigger/run"],
    ):
        trig = chunk.view_as("ak").trigger
        pr = np.stack([np.asarray(trig.period), np.asarray(trig.run)])
        # indices in the chunk of the events with a run
        i_run = np.flatnonzero(~np.isnan(pr[1]))
        n_no_run += pr.shape[1] - len(i_run)
        pr = pr[:, i_run].astype(int)
        is_kept = np.zeros(len(trig), dtype=bool)
        for p, r in np.unique(pr, axis=1).T:
            runid = runid_of[(p, r)]
            idx = i_run[(pr[0] == p) & (pr[1] == r)][: left[runid]]
            left[runid] -= len(idx)
            is_kept[idx] = True
        entries.append(np.flatnonzero(is_kept) + offset)
        offset += len(trig)
    if n_no_run > 0:
        log.warning("%d events in %s have no run and are left out", n_no_run, lh5_file)
    return np.concatenate(entries).tolist() if entries else []
