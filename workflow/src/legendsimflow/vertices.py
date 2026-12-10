# Copyright (C) 2026 Toby Dixon <toby.dixon.23@ucl.ac.uk>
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

"""Primary vertices and primary particles of the simulated events."""

from __future__ import annotations

from pathlib import Path

import awkward as ak
import lh5
import numpy as np
import reboost
import reboost.units
from lgdo import Array, Table, VectorOfVectors


def read_primaries(stp_file: str | Path) -> ak.Array | None:
    """Read the primary vertex and the primary particles of each simulated event.

    Reads the ``vtx`` and ``particles`` tables that remage writes in the `stp`
    file. Returns one record per simulated event, sorted by ``evtid``, with the
    fields that the file holds:

    - ``evtid``;
    - ``xloc``, ``yloc``, ``zloc``: the position of the primary vertex, in mm,
      in the coordinates of the simulated geometry;
    - ``time``: the time of the primary vertex, in ns;
    - ``energy``: the kinetic energy of each primary particle, in keV, only if
      the ``particles`` table is present (remage macro command
      ``/RMG/Output/Vertex/StorePrimaryParticleInformation``).

    An event with more than one primary vertex (e.g. one per electron in a
    double-beta decay) gets the position and time of its first vertex, and the
    energies of the primary particles of all its vertices.

    Returns ``None`` if the file holds neither positions nor particles.
    """
    stp_file = str(stp_file)
    tables = lh5.ls(stp_file)

    fields = {}
    if "vtx" in tables:
        vtx_fields = {f.removeprefix("vtx/") for f in lh5.ls(stp_file, "vtx/")}
        # without positions (/RMG/Output/Vertex/SkipPrimaryVertexOutput) the
        # vertex table is not useful
        if {"xloc", "yloc", "zloc"} <= vtx_fields:
            evtid = lh5.read_as("vtx/evtid", stp_file, library="np")
            # first vertex of each event
            order = np.argsort(evtid, kind="stable")
            evtid, first = np.unique(evtid[order], return_index=True)
            rows = order[first]

            fields["evtid"] = evtid
            for name in ("xloc", "yloc", "zloc"):
                pos = reboost.units.units_conv_ak(
                    lh5.read(f"vtx/{name}", stp_file), "mm"
                )
                fields[name] = ak.values_astype(pos[rows], np.float32)
            if "time" in vtx_fields:
                time = reboost.units.units_conv_ak(lh5.read("vtx/time", stp_file), "ns")
                fields["time"] = ak.values_astype(time[rows], np.float64)

    if "particles" in tables:
        p_evtid = lh5.read_as("particles/evtid", stp_file, library="np")
        ekin = reboost.units.units_conv_ak(lh5.read("particles/ekin", stp_file), "keV")

        order = np.argsort(p_evtid, kind="stable")
        evtid, counts = np.unique(p_evtid[order], return_counts=True)
        energy = ak.unflatten(ak.values_astype(ekin[order], np.float32), counts)

        if "evtid" in fields:
            if not np.array_equal(evtid, fields["evtid"]):
                msg = (
                    f"the vtx and particles tables in {stp_file} list different events"
                )
                raise ValueError(msg)
        else:
            fields["evtid"] = evtid
        fields["energy"] = energy

    if not fields:
        return None

    return ak.zip(fields, depth_limit=1)


def read_evtid_by_tcm(
    stp_file: str | Path, uids: dict[int, str], start_row: int, n_rows: int
) -> np.ndarray:
    """Read the ``evtid`` of a range of rows of the `stp` TCM.

    Parameters
    ----------
    stp_file
        the `stp` file.
    uids
        the detector names by UID, from
        :func:`reboost.utils.get_remage_detector_uids`.
    start_row
        the first TCM row.
    n_rows
        the number of TCM rows.
    """
    tcm = lh5.read_as(
        "tcm", str(stp_file), library="ak", start_row=start_row, n_rows=n_rows
    )
    evtid = reboost.read_hit_field_by_tcm(tcm, stp_file, "evtid", uids, lh5_group="stp")
    # all hits of a TCM row belong to the same simulated event
    return ak.to_numpy(ak.firsts(evtid, axis=-1))


def match_primaries(primaries: ak.Array, evtid: np.ndarray) -> ak.Array:
    """Look up the primaries of each event by its ``evtid``.

    Parameters
    ----------
    primaries
        the output of :func:`read_primaries`.
    evtid
        the ``evtid`` of each event.
    """
    known = primaries.evtid.to_numpy()
    idx = np.minimum(np.searchsorted(known, evtid), max(len(known) - 1, 0))
    missing = (known[idx] != evtid) if len(known) > 0 else np.ones(len(evtid), bool)
    if np.any(missing):
        msg = f"no primary vertex found for evtid {np.unique(evtid[missing])}"
        raise ValueError(msg)

    return primaries[idx]


def build_vtx_table(
    primaries: ak.Array,
    stp_file: str | Path,
    uids: dict[int, str],
    start_row: int,
    n_rows: int,
) -> Table:
    """Build the ``vtx`` table of the events of a range of rows of the `stp` TCM.

    Parameters
    ----------
    primaries
        the output of :func:`read_primaries`.
    stp_file
        the `stp` file.
    uids
        the detector names by UID, from
        :func:`reboost.utils.get_remage_detector_uids`.
    start_row
        the first TCM row.
    n_rows
        the number of TCM rows.
    """
    evtid = read_evtid_by_tcm(stp_file, uids, start_row, n_rows)
    prim = match_primaries(primaries, evtid)

    table = Table(size=n_rows)
    for field, units in (
        ("xloc", "mm"),
        ("yloc", "mm"),
        ("zloc", "mm"),
        ("time", "ns"),
    ):
        if field in prim.fields:
            table.add_field(
                field, Array(prim[field].to_numpy(), attrs={"units": units})
            )
    if "energy" in prim.fields:
        table.add_field("energy", VectorOfVectors(prim.energy, attrs={"units": "keV"}))

    return table
