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

import fnmatch
from collections.abc import Iterable, Sequence

import awkward as ak
import numpy as np
import pyg4ometry
import pygeomhpges
import pygeomtools
from dbetto import AttrsDict


def _get_matching_volumes(
    volume_list: Iterable[str], patterns: str | Sequence[str]
) -> list[str]:
    """Return volumes from `volume_list` whose names match `patterns`.

    Wildcard patterns are supported via :func:`fnmatch.fnmatch`.

    Parameters
    ----------
    volume_list
        List of volume names to search.
    patterns
        Single wildcard pattern string or a list of patterns.

    """
    wildcard_list = [patterns] if isinstance(patterns, str) else patterns

    # find all volumes matching at least one pattern
    matched_list = []
    matched_set = set()
    for key in volume_list:
        for name in wildcard_list:
            if fnmatch.fnmatch(key, name):
                if key not in matched_set:
                    matched_list.append(key)
                    matched_set.add(key)
                break
    return matched_list


def get_lar_minishroud_confine_commands(
    reg: pyg4ometry.geant4.Registry,
    pattern: str | Sequence[str] = "minishroud_tube*",
    inside: bool = True,
    lar_name: str = "liquid_argon",
    outer_radius_in_mm: float | None = None,
    outer_height_in_mm: float | None = None,
) -> list[str]:
    """Extract the commands for the LAr confinement inside/outside the NMS from the GDML.

    Parameters
    ----------
    reg
        The registry describing the geometry.
    pattern
        The pattern used to search for physical volumes of minishrouds.
    inside
        If True, generate points inside the minishroud (NMS) volumes; if False,
        exclude the minishroud volumes from the generation region.
    lar_name
        The name of the physical volume of the LAr.
    outer_radius_in_mm
        If provided, gives an outer radius for the confinement. Only supported
        for outside confinement (inside=False).
    outer_height_in_mm
        If provided, gives an outer height for the confinement. Only supported
        for outside confinement (inside=False).

    Returns
    -------
    A list of confinement commands for remage.

    """
    string_list = _get_matching_volumes(list(reg.physicalVolumeDict.keys()), pattern)

    if len(string_list) == 0:
        msg = f"no physical volumes matching pattern {pattern} found in the GDML!"
        raise ValueError(msg)

    # correct sampling mode
    mode = "IntersectPhysicalWithGeometrical" if inside else "SubtractGeometrical"

    # physical volume sampling

    lines = [
        "/RMG/Generator/Confine Volume",
        f"/RMG/Generator/Confinement/SamplingMode {mode}",
    ]
    lines += [f"/RMG/Generator/Confinement/Physical/AddVolume {lar_name}"]

    if (outer_radius_in_mm is None) != (outer_height_in_mm is None):
        msg = "outer_radius_in_mm and outer_height_in_mm must be provided together"
        raise ValueError(msg)

    if outer_radius_in_mm is not None and outer_height_in_mm is not None:
        if inside:
            msg = (
                "outer_radius and outer_height parameters are only supported for "
                f"outside confinement (inside=False), but inside={inside} was given."
            )
            raise ValueError(msg)
        lines += [
            "/RMG/Generator/Confinement/Geometrical/AddSolid Cylinder",
            f"/RMG/Generator/Confinement/Geometrical/Cylinder/OuterRadius {outer_radius_in_mm} mm",
            f"/RMG/Generator/Confinement/Geometrical/Cylinder/Height {outer_height_in_mm} mm",
        ]

    for s in string_list:
        vol = reg.physicalVolumeDict[s]

        center = vol.position.eval()
        solid = vol.logicalVolume.solid

        # Validate expected geometry structure before accessing attributes
        if not hasattr(solid, "obj1") or solid.obj1 is None:
            msg = (
                f"Expected solid for physical volume '{s}' to have an 'obj1' "
                "attribute representing the outer minishroud cylinder, but it was missing or None."
            )
            raise ValueError(msg)

        outer_ms = solid.obj1

        if not isinstance(outer_ms, pyg4ometry.geant4.solid.Tubs):
            msg = f"Expected solid for physical volume '{s}'.obj1 to be a Tubs,"
            raise ValueError(msg)

        r_max = outer_ms.pRMax
        # pDz is the full length of a pyg4ometry Tubs
        length = outer_ms.pDz

        # type conversions from pyg4ometry types
        if not isinstance(r_max, float | int):
            r_max = r_max.eval()

        if not isinstance(length, float | int):
            length = length.eval()

        command = "AddSolid" if inside else "AddExcludedSolid"
        lines.append(f"/RMG/Generator/Confinement/Geometrical/{command} Cylinder")

        lines.append(
            f"/RMG/Generator/Confinement/Geometrical/CenterPositionX {center[0]} mm"
        )
        lines.append(
            f"/RMG/Generator/Confinement/Geometrical/CenterPositionY {center[1]} mm"
        )
        lines.append(
            f"/RMG/Generator/Confinement/Geometrical/CenterPositionZ {center[2]} mm"
        )
        lines.append(
            f"/RMG/Generator/Confinement/Geometrical/Cylinder/OuterRadius {r_max} mm"
        )
        lines.append(
            f"/RMG/Generator/Confinement/Geometrical/Cylinder/Height {length} mm"
        )

    return lines


def get_minishroud_outer_surface_confine_commands(
    reg: pyg4ometry.geant4.Registry,
    pattern: str | Sequence[str] = "minishroud_tube*",
    surface_max_intersections: int = 10,
) -> list[str]:
    """Extract the commands to sample on the outer surface of the minishrouds (NMS).

    Vertices are sampled on the full surface of the NMS volumes. The ones on the
    inner side (facing the HPGe string) are rejected with one excluded cylinder
    per NMS, whose radius and bottom face lie halfway through the NMS wall. The
    result is the outer side wall and the outer bottom face of each NMS.

    Parameters
    ----------
    reg
        The registry describing the geometry.
    pattern
        The pattern used to search for physical volumes of minishrouds. Each
        solid must be a vertical cylinder closed at the bottom: a ``Tubs``
        minus a narrower ``Tubs`` shifted upwards.
    surface_max_intersections
        Maximum number of intersections of a line with the NMS surface.

    Returns
    -------
    A list of confinement commands for remage.

    """
    string_list = _get_matching_volumes(list(reg.physicalVolumeDict.keys()), pattern)

    if len(string_list) == 0:
        msg = f"no physical volumes matching pattern {pattern} found in the GDML!"
        raise ValueError(msg)

    lines = [
        "/RMG/Generator/Confine Volume",
        "/RMG/Generator/Confinement/SamplingMode SubtractGeometrical",
        "/RMG/Generator/Confinement/FirstSamplingVolume Physical",
        "/RMG/Generator/Confinement/SampleOnSurface true",
        f"/RMG/Generator/Confinement/SurfaceSampleMaxIntersections {surface_max_intersections}",
    ]
    lines += [f"/RMG/Generator/Confinement/Physical/AddVolume {s}" for s in string_list]

    def _val(x):
        return float(x.eval()) if hasattr(x, "eval") else float(x)

    for s in string_list:
        vol = reg.physicalVolumeDict[s]
        solid = vol.logicalVolume.solid

        if not (
            isinstance(solid, pyg4ometry.geant4.solid.Subtraction)
            and isinstance(solid.obj1, pyg4ometry.geant4.solid.Tubs)
            and isinstance(solid.obj2, pyg4ometry.geant4.solid.Tubs)
        ):
            msg = f"solid of physical volume '{s}' is not a Tubs minus a Tubs"
            raise ValueError(msg)

        if any(_val(a) != 0 for a in [*vol.rotation.eval(), *solid.tra2[0].eval()]):
            msg = f"physical volume '{s}' or its inner Tubs is rotated"
            raise ValueError(msg)

        center = [_val(c) for c in vol.position.eval()]
        r_out = _val(solid.obj1.pRMax)
        r_in = _val(solid.obj2.pRMax)
        # pDz is the full length of a pyg4ometry Tubs
        length = _val(solid.obj1.pDz)
        dz_in = _val(solid.tra2[1].eval()[2])

        # z of the outer and inner bottom faces, relative to the NMS center
        z_bottom_out = -length / 2
        z_bottom_in = dz_in - _val(solid.obj2.pDz) / 2
        z_low = (z_bottom_out + z_bottom_in) / 2
        # extend 1 mm above the NMS top
        z_high = length / 2 + 1

        lines += [
            "/RMG/Generator/Confinement/Geometrical/AddExcludedSolid Cylinder",
            f"/RMG/Generator/Confinement/Geometrical/CenterPositionX {center[0]} mm",
            f"/RMG/Generator/Confinement/Geometrical/CenterPositionY {center[1]} mm",
            f"/RMG/Generator/Confinement/Geometrical/CenterPositionZ {center[2] + (z_low + z_high) / 2} mm",
            f"/RMG/Generator/Confinement/Geometrical/Cylinder/OuterRadius {(r_out + r_in) / 2} mm",
            f"/RMG/Generator/Confinement/Geometrical/Cylinder/Height {z_high - z_low} mm",
        ]

    return lines


def get_microshroud_cylinders(
    reg: pyg4ometry.geant4.Registry,
    pattern: str = "hpge_assembly_microshroud_pen_*",
) -> dict[str, AttrsDict]:
    """Find the cylinder enclosing the PEN microshroud of each HPGe detector.

    The microshrouds are the optional PEN films around the HPGe detectors of
    legend-pygeom-l200 (runtime option ``hpge_microshrouds``). Each one is
    made of vertical, unrotated ``Tubs`` pieces named
    ``hpge_assembly_microshroud_pen_<detector>_<piece>``.

    Parameters
    ----------
    reg
        The registry describing the geometry.
    pattern
        The pattern used to search for physical volumes of microshroud pieces.

    Returns
    -------
    For each detector with a microshroud, the outer cylinder of its pieces:
    the axis ``x`` and ``y``, the outer radius ``r``, and the bottom and top
    ``z_low`` and ``z_high``, in mm, in the frame of the LAr (the frame of
    the world in legend-pygeom-l200). Empty if the geometry has no
    microshrouds.
    """
    prefix = pattern.rstrip("*")
    cylinders = {}

    for name in _get_matching_volumes(list(reg.physicalVolumeDict.keys()), pattern):
        vol = reg.physicalVolumeDict[name]
        solid = vol.logicalVolume.solid

        if not isinstance(solid, pyg4ometry.geant4.solid.Tubs):
            msg = f"solid of physical volume '{name}' is not a Tubs"
            raise ValueError(msg)
        if any(float(a) != 0 for a in vol.rotation.eval()):
            msg = f"physical volume '{name}' is rotated"
            raise ValueError(msg)

        det = name.removeprefix(prefix).split("_")[0]
        x, y, z = (float(c) for c in vol.position.eval())
        r, length = (
            float(v.eval()) if hasattr(v, "eval") else float(v)
            for v in (solid.pRMax, solid.pDz)
        )
        # pDz is the full length of a pyg4ometry Tubs
        half_length = length / 2

        if det not in cylinders:
            cylinders[det] = AttrsDict(
                {
                    "x": x,
                    "y": y,
                    "r": r,
                    "z_low": z - half_length,
                    "z_high": z + half_length,
                }
            )
            continue

        cyl = cylinders[det]
        if not np.allclose([x, y], [cyl.x, cyl.y]):
            msg = f"the pieces of the microshroud of {det} are not on one axis"
            raise ValueError(msg)
        cyl.r = max(cyl.r, r)
        cyl.z_low = min(cyl.z_low, z - half_length)
        cyl.z_high = max(cyl.z_high, z + half_length)

    return cylinders


def get_lar_microshroud_confine_commands(
    reg: pyg4ometry.geant4.Registry,
    pattern: str = "hpge_assembly_microshroud_pen_*",
    lar_name: str = "liquid_argon",
) -> list[str]:
    """Extract the commands for the LAr confinement inside the PEN microshrouds.

    The LAr is intersected with the cylinder enclosing each microshroud (see
    :func:`get_microshroud_cylinders`).

    Parameters
    ----------
    reg
        The registry describing the geometry.
    pattern
        The pattern used to search for physical volumes of microshroud pieces.
    lar_name
        The name of the physical volume of the LAr.

    Returns
    -------
    A list of confinement commands for remage.
    """
    cylinders = get_microshroud_cylinders(reg, pattern)

    if len(cylinders) == 0:
        msg = f"no physical volumes matching pattern {pattern} found in the GDML!"
        raise ValueError(msg)

    lines = [
        "/RMG/Generator/Confine Volume",
        "/RMG/Generator/Confinement/SamplingMode IntersectPhysicalWithGeometrical",
        f"/RMG/Generator/Confinement/Physical/AddVolume {lar_name}",
    ]
    for cyl in cylinders.values():
        lines += [
            "/RMG/Generator/Confinement/Geometrical/AddSolid Cylinder",
            f"/RMG/Generator/Confinement/Geometrical/CenterPositionX {cyl.x} mm",
            f"/RMG/Generator/Confinement/Geometrical/CenterPositionY {cyl.y} mm",
            f"/RMG/Generator/Confinement/Geometrical/CenterPositionZ {(cyl.z_low + cyl.z_high) / 2} mm",
            f"/RMG/Generator/Confinement/Geometrical/Cylinder/OuterRadius {cyl.r} mm",
            f"/RMG/Generator/Confinement/Geometrical/Cylinder/Height {cyl.z_high - cyl.z_low} mm",
        ]

    return lines


def is_in_minishroud(
    xloc: ak.Array,
    yloc: ak.Array,
    zloc: ak.Array,
    reg: pyg4ometry.geant4.Registry,
    pattern: str | Sequence[str] = "minishroud_tube*",
) -> ak.Array:
    """Find the positions inside a minishroud (NMS).

    Each NMS is taken as the full cylinder of its outer tube, with the axis along z.
    This includes the LAr enclosed by the NMS and not only its wall.

    Parameters
    ----------
    xloc, yloc, zloc
        Global positions in mm, as arrays of the same jagged shape.
    reg
        The registry describing the geometry.
    pattern
        The pattern used to search for physical volumes of minishrouds.

    Returns
    -------
    Array of booleans with the shape of the positions, `True` where the position
    is inside at least one NMS.

    """
    string_list = _get_matching_volumes(list(reg.physicalVolumeDict.keys()), pattern)

    if len(string_list) == 0:
        msg = f"no physical volumes matching pattern {pattern} found in the GDML!"
        raise ValueError(msg)

    counts = ak.num(xloc, axis=-1)
    x, y, z = (ak.to_numpy(ak.flatten(a)) for a in (xloc, yloc, zloc))
    inside = np.zeros(len(x), dtype=bool)

    def _val(v):
        return float(v.eval()) if hasattr(v, "eval") else float(v)

    for s in string_list:
        vol = reg.physicalVolumeDict[s]
        solid = vol.logicalVolume.solid

        if not (
            isinstance(solid, pyg4ometry.geant4.solid.Subtraction)
            and isinstance(solid.obj1, pyg4ometry.geant4.solid.Tubs)
        ):
            msg = f"solid of physical volume '{s}' is not a Tubs minus a solid"
            raise ValueError(msg)

        center = [_val(c) for c in vol.position.eval()]
        r_max = _val(solid.obj1.pRMax)
        # pDz is the full length of a pyg4ometry Tubs
        length = _val(solid.obj1.pDz)

        inside |= (np.abs(z - center[2]) < length / 2) & (
            (x - center[0]) ** 2 + (y - center[1]) ** 2 < r_max**2
        )

    return ak.unflatten(inside, counts)


def is_in_borehole(
    xloc: ak.Array,
    yloc: ak.Array,
    zloc: ak.Array,
    reg: pyg4ometry.geant4.Registry,
    det: str | Sequence[str],
    **kwargs,
) -> ak.Array:
    """Find the positions inside the borehole of inverted coaxial HPGe detectors.

    Parameters
    ----------
    xloc, yloc, zloc
        Global positions in mm, as arrays of the same jagged shape.
    reg
        The registry describing the geometry. It must have the detector
        metadata, as in a GDML file written by ``pygeomtools.write_pygeom()``.
    det
        The detector names, or patterns with wildcards.
    **kwargs
        Further arguments for ``pygeomhpges.make_hpge()``.

    Returns
    -------
    Array of booleans with the shape of the positions, `True` where the position
    is inside the borehole of at least one of the detectors.

    """
    det_list = _get_matching_volumes(list(reg.physicalVolumeDict.keys()), det)

    if len(det_list) == 0:
        msg = f"no physical volumes matching {det} found in the GDML!"
        raise ValueError(msg)

    counts = ak.num(xloc, axis=-1)
    points = np.stack([ak.to_numpy(ak.flatten(a)) for a in (xloc, yloc, zloc)], axis=-1)
    inside = np.zeros(len(points), dtype=bool)

    for d in det_list:
        meta = pygeomtools.detectors.get_sensvol_metadata(reg, d)
        hpge = pygeomhpges.make_hpge(meta, registry=None, **kwargs)

        if not hasattr(hpge, "is_inside_borehole"):
            msg = f"detector '{d}' is a {type(hpge).__name__}, it has no borehole"
            raise ValueError(msg)

        # the HPGe coordinates are relative to the position of the detector
        points_det = points - np.array(reg.physicalVolumeDict[d].position.eval())
        inside |= hpge.is_inside_borehole(points_det)

    return ak.unflatten(inside, counts)


def is_in_fiber_barrel(
    xloc: ak.Array,
    yloc: ak.Array,
    zloc: ak.Array,
    reg: pyg4ometry.geant4.Registry,
    barrel: str,
) -> ak.Array:
    """Find the positions inside the inner or the outer barrel of SiPM fibers.

    The barrel is taken as a cylinder around the z axis. Its radius is the mean
    distance of the fiber centers from the axis. It reaches from the lowest to the
    highest end of the straight fibers; the bends at the fiber ends are not
    included. Both fiber models of the geometry work: single fibers (one box
    per fiber) and modules (one tube segment per module).

    Parameters
    ----------
    xloc, yloc, zloc
        Global positions in mm, as arrays of the same jagged shape.
    reg
        The registry describing the geometry.
    barrel
        ``inner`` or ``outer``.

    Returns
    -------
    Array of booleans with the shape of the positions, `True` where the position
    is inside the barrel.

    """
    pattern = f"fiber_{barrel}_barrel_coating_tpb_*"
    fibers = [
        n
        for n in _get_matching_volumes(list(reg.physicalVolumeDict.keys()), pattern)
        if "_bend" not in n
    ]
    if len(fibers) == 0:
        msg = f"no physical volumes matching pattern {pattern} found in the GDML!"
        raise ValueError(msg)

    def _val(v):
        return float(v.eval()) if hasattr(v, "eval") else float(v)

    radii, z_low, z_high = [], [], []
    for f in fibers:
        vol = reg.physicalVolumeDict[f]
        solid = vol.logicalVolume.solid
        pos = [_val(c) for c in vol.position.eval()]

        # the full lengths: pZ of a Box, pDz of a pyg4ometry Tubs
        if isinstance(solid, pyg4ometry.geant4.solid.Box):
            radii.append(np.hypot(pos[0], pos[1]))
            length = _val(solid.pZ)
        elif isinstance(solid, pyg4ometry.geant4.solid.Tubs) and np.allclose(
            pos[:2], 0
        ):
            radii.append((_val(solid.pRMin) + _val(solid.pRMax)) / 2)
            length = _val(solid.pDz)
        else:
            msg = f"fiber volume '{f}' is neither a box nor a tube around the z axis"
            raise ValueError(msg)
        z_low.append(pos[2] - length / 2)
        z_high.append(pos[2] + length / 2)

    radius = np.mean(radii)

    counts = ak.num(xloc, axis=-1)
    x, y, z = (ak.to_numpy(ak.flatten(a)) for a in (xloc, yloc, zloc))
    inside = (x**2 + y**2 < radius**2) & (z > min(z_low)) & (z < max(z_high))

    return ak.unflatten(inside, counts)
