# Copyright (C) 2026 Louis Varriano <louis.varriano@gmail.com>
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
"""Vertices of ⁴²K collected from the LAr on surfaces near the HPGe detectors.

⁴²K ions drift in the LAr and stick to the nearest surface. The decays on the
surfaces of each HPGe detector are taken in proportion to the volume of the LAr
region attributed to it (``--lar-region``):

``microshroud``
    the LAr inside the PEN microshroud of the detector;
``minishroud``
    the LAr inside the minishrouds, each point attributed to the closest
    detector;
``between-shrouds``
    the same, without the LAr inside the microshrouds.

The decays of a detector are then placed uniformly, by area, on its surface
(``--population hpge-surface``) or on the outer surface of its microshroud
(``--population microshroud-surface``), the closed cylinder enclosing it.

With ``--population hpge-surface``, the LAr in the borehole of an ICPC
detector can only reach the borehole walls: the share of the decays from this
LAr is placed on the borehole surfaces, the share from the rest of the LAr on
the other surfaces of the detector.

The LAr volumes come from points sampled uniformly by remage in the LAr and the
HPGe detectors inside the cylinders of the region. The exact volume of the HPGe
detectors sets the absolute scale: the LAr volume is the HPGe volume times the
ratio of LAr points to HPGe points.
"""

from __future__ import annotations

import argparse
import logging
import tempfile
from collections.abc import Mapping
from pathlib import Path

import awkward as ak
import lh5
import numpy as np
import pyg4ometry
import pygeomhpges
import pygeomtools
from dbetto import AttrsDict
from lgdo import Array, Table
from numpy.typing import NDArray
from revertex import core, sampling, utils

from . import confine

log = logging.getLogger(__name__)


def assign_lar_points(
    xyz: NDArray,
    hpge_cylinders: Mapping[str, Mapping[str, float]],
    microshroud_cylinders: Mapping[str, Mapping[str, float]],
    chunk_size: int = 100_000,
) -> tuple[NDArray[np.int64], NDArray[np.int64]]:
    """Attribute LAr points to HPGe detectors.

    Cylinders are given as ``x``, ``y`` (axis), ``r`` (radius), ``z_low`` and
    ``z_high``, in mm (see :func:`.confine.get_microshroud_cylinders`).

    Parameters
    ----------
    xyz
        Positions of the points in mm, with shape ``(n, 3)``.
    hpge_cylinders
        The cylinder enclosing each HPGe detector.
    microshroud_cylinders
        The cylinder enclosing the microshroud of the detectors that have one.

    Returns
    -------
    closest
        Index (in `hpge_cylinders`) of the closest detector to each point. The
        distance is the one to the cylinder enclosing the detector.
    in_microshroud
        Index of the detector whose microshroud holds the point, -1 if none.
    """
    names = list(hpge_cylinders)
    det = {
        k: np.array([hpge_cylinders[d][k] for d in names])
        for k in ("x", "y", "r", "z_low", "z_high")
    }

    closest = np.empty(len(xyz), dtype=np.int64)
    for start in range(0, len(xyz), chunk_size):
        x, y, z = xyz[start : start + chunk_size, :, None].transpose(1, 0, 2)
        rho = np.hypot(x - det["x"], y - det["y"])
        dz = np.maximum(det["z_low"] - z, z - det["z_high"])
        dist = np.hypot(np.clip(rho - det["r"], 0, None), np.clip(dz, 0, None))
        closest[start : start + chunk_size] = np.argmin(dist, axis=1)

    in_microshroud = np.full(len(xyz), -1, dtype=np.int64)
    for d, cyl in microshroud_cylinders.items():
        inside = (
            (np.hypot(xyz[:, 0] - cyl["x"], xyz[:, 1] - cyl["y"]) <= cyl["r"])
            & (xyz[:, 2] >= cyl["z_low"])
            & (xyz[:, 2] <= cyl["z_high"])
        )
        in_microshroud[inside] = names.index(d)

    return closest, in_microshroud


def get_borehole(meta: Mapping) -> AttrsDict | None:
    """Borehole of an ICPC detector from its metadata, ``None`` if it has none.

    Returns the radius at the bottom (``r_bottom``) and at the top (``r_top``)
    of the borehole, and the heights of its bottom, of the start of its taper
    and of its top (``z_bottom``, ``z_taper``, ``z_top``), in mm, in the
    coordinates of the detector profile (pygeomhpges).
    """
    geom = meta["geometry"]
    if meta["type"] != "icpc" or geom["borehole"]["depth_in_mm"] <= 0:
        return None
    bh, taper = geom["borehole"], geom["taper"]["borehole"]
    height = geom["height_in_mm"]
    return AttrsDict(
        {
            "r_bottom": bh["radius_in_mm"],
            "r_top": bh["radius_in_mm"]
            + taper["height_in_mm"] * np.tan(np.radians(taper["angle_in_deg"])),
            "z_bottom": height - bh["depth_in_mm"],
            "z_taper": height - taper["height_in_mm"],
            "z_top": height,
        }
    )


def is_in_borehole(
    rho: NDArray, z: NDArray, borehole: Mapping[str, float], tol: float = 0
) -> NDArray[np.bool_]:
    """Whether points (radius `rho` and height `z`, mm) are in the borehole, within `tol`."""
    b = borehole
    slope = (b["r_top"] - b["r_bottom"]) / max(b["z_top"] - b["z_taper"], 1e-12)
    radius = b["r_bottom"] + slope * np.clip(z - b["z_taper"], 0, None)
    return (z >= b["z_bottom"] - tol) & (z <= b["z_top"] + tol) & (rho <= radius + tol)


def sample_hpge_segments(
    n: int,
    hpge: pygeomhpges.HPGe,
    indices: NDArray[np.int64],
    rng: np.random.Generator,
) -> NDArray:
    """Sample `n` points uniformly, by area, on some segments of the HPGe profile.

    The positions are in the coordinates of the detector (mm). Same method as
    the surface generator of revertex, which only selects by surface type.
    """
    areas = hpge.surface_area(indices).magnitude
    sides = rng.choice(indices, size=n, p=areas / areas.sum())
    s1, s2 = pygeomhpges.utils.get_line_segments(*hpge.get_profile())
    frac = sampling.sample_proportional_radius(
        s1[sides, 0], s2[sides, 0], size=n, seed=int(rng.integers(2**31 - 1))
    )
    rz = s1[sides] + (s2[sides] - s1[sides]) * frac[:, None]
    phi = rng.uniform(0, 2 * np.pi, n)
    return np.column_stack([rz[:, 0] * np.cos(phi), rz[:, 0] * np.sin(phi), rz[:, 1]])


def sample_cylinder_surface(
    n: int, cylinder: Mapping[str, float], rng: np.random.Generator
) -> NDArray:
    """Sample `n` points uniformly on the closed surface of a vertical cylinder (mm)."""
    r, h = cylinder["r"], cylinder["z_high"] - cylinder["z_low"]
    # side wall, bottom face, top face
    part = rng.choice(3, size=n, p=np.array([2 * h, r, r]) / (2 * h + 2 * r))
    phi = rng.uniform(0, 2 * np.pi, n)
    rho = np.where(part == 0, r, r * np.sqrt(rng.uniform(0, 1, n)))
    z = np.select(
        [part == 0, part == 1],
        [rng.uniform(0, h, n), np.zeros(n)],
        np.full(n, h),
    )
    return np.column_stack(
        [
            cylinder["x"] + rho * np.cos(phi),
            cylinder["y"] + rho * np.sin(phi),
            cylinder["z_low"] + z,
        ]
    )


def sample_lar_volumes(
    gdml: str | Path,
    lar_region: str,
    n_points: int,
    rng: np.random.Generator,
    work_dir: str | Path | None = None,
) -> AttrsDict:
    """Volume of the LAr region attributed to each HPGe detector.

    See the module documentation for the method and the regions.

    `work_dir` holds the temporary remage output (default: the system's).

    Returns
    -------
    For each HPGe detector of the geometry: ``uid``, the LAr ``volume`` and
    its statistical ``volume_error`` (mm³) and the number of LAr points
    attributed to it (``n_points``). The same for the part of these points in
    the borehole of the detector (``volume_borehole``,
    ``volume_borehole_error``, ``n_points_borehole``). The detector objects
    (``hpges``, pygeomhpges), positions (``positions``) and boreholes
    (``boreholes``, see :func:`get_borehole`), and the ``microshrouds``
    cylinders, are also returned.
    """
    reg = pyg4ometry.gdml.Reader(str(gdml)).getRegistry()
    sensvols = pygeomtools.get_all_sensvols(reg)
    names = [d for d, info in sensvols.items() if info.detector_type == "germanium"]
    hpges, positions = utils.get_hpges(reg, names)
    microshrouds = confine.get_microshroud_cylinders(reg)

    hpge_cylinders = {}
    for d in names:
        if any(float(a) != 0 for a in reg.physicalVolumeDict[d].rotation.eval()):
            msg = f"HPGe detector {d} is rotated"
            raise ValueError(msg)
        r, z = (np.asarray(a, dtype=float) for a in hpges[d].get_profile())
        x0, y0, z0 = (float(c) for c in positions[d])
        hpge_cylinders[d] = {
            "x": x0,
            "y": y0,
            "r": r.max(),
            "z_low": z0 + z.min(),
            "z_high": z0 + z.max(),
        }

    if lar_region in ("microshroud", "between-shrouds") and not microshrouds:
        msg = f"the LAr region {lar_region!r} needs a geometry with microshrouds"
        raise ValueError(msg)

    # the HPGe detectors entirely inside the sampled cylinders: their volume sets
    # the scale. Other solids in the cylinders are not sampled.
    if lar_region == "microshroud":
        lines = confine.get_lar_microshroud_confine_commands(reg)
        inside = list(microshrouds)
    else:
        lines = confine.get_lar_minishroud_confine_commands(reg, inside=True)
        corners = [
            [
                [c["x"] + dx * c["r"], c["y"] + dy * c["r"], z]
                for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1))
                for z in (c["z_low"], c["z_high"])
            ]
            for c in hpge_cylinders.values()
        ]
        xc, yc, zc = (
            ak.Array([[p[k] for p in ps] for ps in corners]) for k in range(3)
        )
        in_ms = ak.all(confine.is_in_minishroud(xc, yc, zc, reg), axis=-1)
        inside = [d for d, ok in zip(names, in_ms, strict=True) if ok]

    # pygeomhpges cannot test points in some solids (e.g. a detector with a
    # crack, a Subtraction): such detectors do not set the scale
    usable = []
    for d in inside:
        try:
            hpges[d].is_inside(np.zeros((1, 3)))
            usable.append(d)
        except NotImplementedError:
            log.info(
                "%s: no point test for its solid, not used for the volume scale", d
            )
    inside = usable

    if not inside:
        msg = f"no HPGe detector lies entirely in the LAr region {lar_region!r}"
        raise ValueError(msg)

    lines += ["/RMG/Generator/Confinement/FirstSamplingVolume Geometrical"]
    lines += [f"/RMG/Generator/Confinement/Physical/AddVolume {d}" for d in inside]

    # remage is only in the pixi environment, not in the pip installation
    from remage import remage_run  # noqa: PLC0415

    with tempfile.TemporaryDirectory(dir=work_dir) as tmp:
        out = Path(tmp) / "lar-points.lh5"
        remage_run(
            [
                # registered only to make remage write its output, with the vertices
                f"/RMG/Geometry/RegisterDetector Germanium {inside[0]} 1",
                "/RMG/Geometry/GDMLDisableOverlapCheck",
                f"/RMG/Manager/Randomization/Seed {rng.integers(1, 2**31 - 1)}",
                "/run/initialize",
                *lines,
                # electrons of 1 eV stop at once: no tracking through the geometry
                "/RMG/Generator/Select GPS",
                "/gps/particle e-",
                "/gps/energy 1 eV",
                f"/run/beamOn {n_points}",
            ],
            gdml_files=str(gdml),
            output=str(out),
            raise_on_error=True,
        )
        vtx = lh5.read("vtx", out)
        xyz = np.column_stack(
            [
                vtx[k].view_as("np", with_units=True).to("mm").magnitude
                for k in ("xloc", "yloc", "zloc")
            ]
        )

    in_ge = np.zeros(len(xyz), dtype=bool)
    for d in inside:
        in_ge |= hpges[d].is_inside(xyz - np.asarray(positions[d], dtype=float))

    n_ge = in_ge.sum()
    mm3_per_point = sum(hpges[d].volume.to("mm**3").magnitude for d in inside) / n_ge
    lar = xyz[~in_ge]

    closest, in_micro = assign_lar_points(lar, hpge_cylinders, microshrouds)
    if lar_region == "microshroud":
        owner = in_micro
    elif lar_region == "minishroud":
        owner = closest
    else:
        owner = np.where(in_micro < 0, closest, -1)

    counts = np.bincount(owner[owner >= 0], minlength=len(names))

    # the metadata gives the borehole of every detector class, unlike pygeomhpges
    boreholes = {
        d: get_borehole(pygeomtools.get_sensvol_metadata(reg, d)) for d in names
    }
    counts_borehole = np.zeros(len(names), dtype=np.int64)
    for i, d in enumerate(names):
        if boreholes[d] is not None:
            local = lar[owner == i] - np.asarray(positions[d], dtype=float)
            rho = np.hypot(local[:, 0], local[:, 1])
            counts_borehole[i] = is_in_borehole(rho, local[:, 2], boreholes[d]).sum()
    log.info(
        "%d points: %d in the HPGe detectors, %d in the LAr, %d of them in the region",
        len(xyz),
        n_ge,
        len(lar),
        counts.sum(),
    )

    return AttrsDict(
        {
            "uid": np.array([sensvols[d].uid for d in names]),
            "volume": counts * mm3_per_point,
            # binomial errors of the point counts, and of the HPGe point count
            # (scale)
            "volume_error": counts
            * mm3_per_point
            * np.sqrt(1 / np.maximum(counts, 1) + 1 / n_ge),
            "n_points": counts,
            "volume_borehole": counts_borehole * mm3_per_point,
            "volume_borehole_error": counts_borehole
            * mm3_per_point
            * np.sqrt(1 / np.maximum(counts_borehole, 1) + 1 / n_ge),
            "n_points_borehole": counts_borehole,
            "names": names,
            "hpges": hpges,
            "positions": positions,
            "boreholes": boreholes,
            "microshrouds": microshrouds,
        }
    )


def cli(args: list[str] | None = None) -> None:
    """Command line interface, ``legend-simflow-k42-surface-vtx``."""
    parser = argparse.ArgumentParser(
        prog="legend-simflow-k42-surface-vtx",
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--gdml", required=True, help="geometry (GDML file)")
    parser.add_argument("--out-file", required=True, help="output LH5 file")
    parser.add_argument(
        "--n-events", required=True, type=int, help="number of vertices"
    )
    parser.add_argument(
        "--population",
        required=True,
        choices=["hpge-surface", "microshroud-surface"],
        help="surfaces the vertices are placed on",
    )
    parser.add_argument(
        "--lar-region",
        required=True,
        choices=["microshroud", "minishroud", "between-shrouds"],
        help="LAr region whose volume sets the share of each detector",
    )
    parser.add_argument(
        "--surface-type",
        choices=["nplus", "pplus", "passive"],
        default=None,
        help="HPGe surface type (hpge-surface only, default: all surfaces)",
    )
    parser.add_argument(
        "--n-lar-points",
        type=lambda s: int(float(s)),
        default=1_000_000,
        help="points sampled in the LAr and HPGe detectors (default: 1e6)",
    )
    parser.add_argument("--seed", type=int, default=None, help="random seed")
    args = parser.parse_args(args)

    logging.basicConfig(level=logging.INFO)
    rng = np.random.default_rng(args.seed)

    if args.population == "microshroud-surface" and args.surface_type is not None:
        parser.error("--surface-type applies to hpge-surface only")

    # the LAr in the boreholes goes to the borehole walls
    split_borehole = args.population == "hpge-surface"
    if split_borehole and args.surface_type not in (None, "nplus"):
        parser.error(
            "with hpge-surface, the decays from the borehole LAr are on the borehole "
            "surfaces (n+): --surface-type must be nplus or left out"
        )

    lar = sample_lar_volumes(
        args.gdml, args.lar_region, args.n_lar_points, rng, Path(args.out_file).parent
    )

    weight = lar.volume.copy()
    if args.population == "microshroud-surface":
        # the LAr closest to a detector without microshroud is left to its own surface
        no_micro = np.array([d not in lar.microshrouds for d in lar.names])
        log.info(
            "%.1f cm³ of LAr attributed to detectors without microshroud, not used",
            weight[no_micro].sum() / 1e3,
        )
        weight[no_micro] = 0

    if weight.sum() == 0:
        msg = f"no LAr in the region {args.lar_region!r} for the population {args.population!r}"
        raise RuntimeError(msg)

    weight_borehole = lar.volume_borehole if split_borehole else np.zeros_like(weight)
    # one share for the borehole of each detector, one for the rest of its LAr
    n_split = rng.multinomial(
        args.n_events,
        np.column_stack([weight - weight_borehole, weight_borehole]).ravel()
        / weight.sum(),
    ).reshape(-1, 2)
    n_vertices = n_split.sum(axis=1)
    n_vertices_borehole = n_split[:, 1]

    pos = []
    for d, n, n_bh in zip(lar.names, n_split[:, 0], n_vertices_borehole, strict=True):
        if n + n_bh == 0:
            continue
        if args.population == "microshroud-surface":
            pos.append(sample_cylinder_surface(int(n), lar.microshrouds[d], rng))
            continue

        hpge = lar.hpges[d]
        r, z = (np.asarray(a, dtype=float) for a in hpge.get_profile())
        s1, s2 = pygeomhpges.utils.get_line_segments(r, z)
        mid = (s1 + s2) / 2
        has_area = hpge.surface_area().magnitude > 0
        on_borehole = np.zeros(len(mid), dtype=bool)
        if lar.boreholes[d] is not None:
            on_borehole = has_area & is_in_borehole(
                mid[:, 0], mid[:, 1], lar.boreholes[d], tol=1e-6
            )
        on_rest = np.zeros(len(mid), dtype=bool)
        on_rest[utils.get_surface_indices(hpge, args.surface_type)] = True
        on_rest &= has_area & ~on_borehole

        for n_share, on, what in ((n, on_rest, "outside"), (n_bh, on_borehole, "in")):
            if n_share == 0:
                continue
            if not on.any():
                msg = (
                    f"{d}: no surface of the detector profile lies {what} its borehole"
                )
                raise RuntimeError(msg)
            pos.append(
                sample_hpge_segments(int(n_share), hpge, np.flatnonzero(on), rng)
                + np.asarray(lar.positions[d], dtype=float)
            )

    # remage reads the vertices in order: mix the detectors
    pos = rng.permutation(np.concatenate(pos))

    lh5.write(
        core.convert_output_pos(
            ak.Array({"xloc": pos[:, 0], "yloc": pos[:, 1], "zloc": pos[:, 2]})
        ),
        "vtx/pos",
        args.out_file,
        wo_mode="of",
    )

    volumes = Table(
        {
            "uid": Array(lar.uid),
            "lar_volume": Array(lar.volume / 1e3, attrs={"units": "cm^3"}),
            "lar_volume_error": Array(lar.volume_error / 1e3, attrs={"units": "cm^3"}),
            "n_lar_points": Array(lar.n_points),
            "n_vertices": Array(n_vertices),
        },
        attrs={"population": args.population, "lar_region": args.lar_region},
    )
    if split_borehole:
        volumes.add_field(
            "lar_volume_borehole",
            Array(lar.volume_borehole / 1e3, attrs={"units": "cm^3"}),
        )
        volumes.add_field(
            "lar_volume_borehole_error",
            Array(lar.volume_borehole_error / 1e3, attrs={"units": "cm^3"}),
        )
        volumes.add_field("n_vertices_borehole", Array(n_vertices_borehole))
    lh5.write(volumes, "vtx/lar_volumes", args.out_file, wo_mode="append")
