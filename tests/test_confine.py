from __future__ import annotations

import awkward as ak
import numpy as np
import pyg4ometry
import pygeomhpges
import pygeomtools
import pytest

from legendsimflow import commands, confine


def test_get_lar_minishroud_confine_commands(test_generate_gdml):
    lines = confine.get_lar_minishroud_confine_commands(test_generate_gdml, inside=True)

    assert len(lines) > 0
    assert isinstance(lines, list)

    assert "/RMG/Generator/Confinement/Geometrical/AddSolid Cylinder" in lines
    # the cylinders are as long as the minishrouds
    assert "/RMG/Generator/Confinement/Geometrical/Cylinder/Height 1000 mm" in lines
    assert not any(
        line.startswith("/RMG/Generator/Confinement/Geometrical/Cylinder/Height 2000")
        for line in lines
    )

    lines_outside = confine.get_lar_minishroud_confine_commands(
        test_generate_gdml, inside=False
    )

    assert len(lines_outside) > 0
    assert isinstance(lines_outside, list)

    assert (
        "/RMG/Generator/Confinement/Geometrical/AddExcludedSolid Cylinder"
        in lines_outside
    )

    with pytest.raises(ValueError):
        confine.get_lar_minishroud_confine_commands(
            test_generate_gdml, pattern="non_existent_pattern*"
        )
    with pytest.raises(ValueError):
        # exist pattern but not a nms
        confine.get_lar_minishroud_confine_commands(test_generate_gdml, pattern="V**")

    # test with eval

    lines_eval = commands.get_confinement_from_function(
        "legendsimflow.confine.get_lar_minishroud_confine_commands(<...>,inside=True)",
        test_generate_gdml,
    )
    assert lines_eval == lines

    lines_outside_eval = commands.get_confinement_from_function(
        "legendsimflow.confine.get_lar_minishroud_confine_commands(<...>,inside=False)",
        test_generate_gdml,
    )
    assert lines_outside_eval == lines_outside

    # test with string
    lines_eval_string = commands.get_confinement_from_function(
        "legendsimflow.confine.get_lar_minishroud_confine_commands(<...>,lar_name= 'liquid_argon',inside=True)",
        test_generate_gdml,
    )
    assert lines_eval_string == lines

    # without any kwarg
    lines_eval_args = commands.get_confinement_from_function(
        "legendsimflow.confine.get_lar_minishroud_confine_commands(<...>,'minishroud_tube*',True,lar_name= 'liquid_argon')",
        test_generate_gdml,
    )
    assert lines_eval_args == lines

    # outer cylinder: valid outside confinement
    lines_outer = confine.get_lar_minishroud_confine_commands(
        test_generate_gdml,
        inside=False,
        outer_radius_in_mm=1000,
        outer_height_in_mm=2000,
    )
    assert "/RMG/Generator/Confinement/Geometrical/AddSolid Cylinder" in lines_outer
    assert (
        "/RMG/Generator/Confinement/Geometrical/Cylinder/OuterRadius 1000 mm"
        in lines_outer
    )
    assert (
        "/RMG/Generator/Confinement/Geometrical/Cylinder/Height 2000 mm" in lines_outer
    )

    # outer cylinder: raises when inside=True
    with pytest.raises(ValueError):
        confine.get_lar_minishroud_confine_commands(
            test_generate_gdml,
            inside=True,
            outer_radius_in_mm=1000,
            outer_height_in_mm=2000,
        )

    # outer cylinder: raises when only one parameter is given
    with pytest.raises(ValueError):
        confine.get_lar_minishroud_confine_commands(
            test_generate_gdml, inside=False, outer_radius_in_mm=1000
        )
    with pytest.raises(ValueError):
        confine.get_lar_minishroud_confine_commands(
            test_generate_gdml, inside=False, outer_height_in_mm=2000
        )


def test_get_minishroud_outer_surface_confine_commands(test_generate_gdml):
    lines = confine.get_minishroud_outer_surface_confine_commands(test_generate_gdml)

    assert "/RMG/Generator/Confinement/SamplingMode SubtractGeometrical" in lines
    assert "/RMG/Generator/Confinement/SampleOnSurface true" in lines
    n_nms = sum("Physical/AddVolume minishroud_tube" in line for line in lines)
    assert n_nms > 0
    assert sum("AddExcludedSolid Cylinder" in line for line in lines) == n_nms

    # the excluded cylinder cuts halfway through the 0.125 mm thick wall
    radii = [line.split()[1] for line in lines if "Cylinder/OuterRadius" in line]
    assert "50.9375" in radii

    assert lines == commands.get_confinement_from_function(
        "legendsimflow.confine.get_minishroud_outer_surface_confine_commands(<...>)",
        test_generate_gdml,
    )

    with pytest.raises(ValueError):
        confine.get_minishroud_outer_surface_confine_commands(
            test_generate_gdml, pattern="non_existent_pattern*"
        )
    with pytest.raises(ValueError):
        confine.get_minishroud_outer_surface_confine_commands(
            test_generate_gdml, pattern="V**"
        )


def test_is_in_minishroud(test_generate_gdml):
    reg = test_generate_gdml
    vol = reg.physicalVolumeDict[
        confine._get_matching_volumes(
            list(reg.physicalVolumeDict.keys()), "minishroud_tube*"
        )[0]
    ]
    cx, cy, cz = (float(c) for c in vol.position.eval())
    tube = vol.logicalVolume.solid.obj1
    r_max, length = float(tube.pRMax), float(tube.pDz)

    # inside, outside in radius, outside in height, and an empty event
    x = ak.Array([[cx, cx + r_max + 1], [cx], []])
    y = ak.Array([[cy, cy], [cy], []])
    z = ak.Array([[cz, cz], [cz + length], []])

    inside = confine.is_in_minishroud(x, y, z, reg)
    assert inside.tolist() == [[True, False], [False], []]

    with pytest.raises(ValueError):
        confine.is_in_minishroud(x, y, z, reg, pattern="non_existent_pattern*")
    with pytest.raises(ValueError):
        confine.is_in_minishroud(x, y, z, reg, pattern="V**")


def test_is_in_fiber_barrel(test_generate_gdml):
    reg = test_generate_gdml
    # radius, center and length of each barrel, from one straight fiber module
    barrels = {}
    for barrel in ("inner", "outer"):
        name = next(
            n
            for n in confine._get_matching_volumes(
                list(reg.physicalVolumeDict.keys()),
                f"fiber_{barrel}_barrel_coating_tpb_*",
            )
            if "_bend" not in n
        )
        vol = reg.physicalVolumeDict[name]
        tube = vol.logicalVolume.solid
        barrels[barrel] = (
            (float(tube.pRMin) + float(tube.pRMax)) / 2,
            float(vol.position.eval()[2]),
            float(tube.pDz),
        )
    r_in, z_in, length_in = barrels["inner"]
    r_out = barrels["outer"][0]

    # inside the inner barrel, between the barrels, outside both; above the
    # inner barrel; an empty event
    r_mid = (r_in + r_out) / 2
    x = ak.Array([[r_in - 1, r_mid, r_out + 1], [0], []])
    y = ak.Array([[0, 0, 0], [0], []])
    z = ak.Array([[z_in, z_in, z_in], [z_in + length_in], []])

    inside = confine.is_in_fiber_barrel(x, y, z, reg, barrel="inner")
    assert inside.tolist() == [[True, False, False], [False], []]
    inside = confine.is_in_fiber_barrel(x, y, z, reg, barrel="outer")
    assert inside.tolist()[0] == [True, True, False]

    with pytest.raises(ValueError):
        confine.is_in_fiber_barrel(x, y, z, reg, barrel="middle")


def test_is_in_borehole(test_generate_gdml_file):
    # the detector metadata is only in the registry read from a GDML file
    reg = pyg4ometry.gdml.Reader(test_generate_gdml_file).getRegistry()

    det = "V02160B"
    center = np.array(reg.physicalVolumeDict[det].position.eval())
    hpge = pygeomhpges.make_hpge(
        pygeomtools.detectors.get_sensvol_metadata(reg, det), registry=None
    )
    r_bore, z_bore = max(hpge.borehole_r), np.mean(hpge.borehole_z)

    # on the axis in the borehole, and outside in radius
    x = ak.Array([[center[0], center[0] + 3 * r_bore], []])
    y = ak.Array([[center[1], center[1]], []])
    z = ak.Array([[center[2] + z_bore, center[2] + z_bore], []])

    inside = confine.is_in_borehole(x, y, z, reg, det=det)
    assert inside.tolist() == [[True, False], []]
    assert confine.is_in_borehole(x, y, z, reg, det="V*").tolist() == inside.tolist()
    assert not confine.is_in_borehole(x, y, z, reg, det="V05261B")[0, 0]

    with pytest.raises(ValueError):
        confine.is_in_borehole(x, y, z, reg, det="non_existent_detector*")
    with pytest.raises(ValueError):
        # a BEGe has no borehole
        confine.is_in_borehole(x, y, z, reg, det="B00035C")


def test_get_microshroud_cylinders(test_generate_gdml, test_generate_gdml_microshrouds):
    assert confine.get_microshroud_cylinders(test_generate_gdml) == {}

    reg = pyg4ometry.gdml.Reader(test_generate_gdml_microshrouds).getRegistry()
    cylinders = confine.get_microshroud_cylinders(reg)
    assert len(cylinders) > 0

    det = "V02160B"
    cyl = cylinders[det]
    hpge = pygeomhpges.make_hpge(
        pygeomtools.detectors.get_sensvol_metadata(reg, det), registry=None
    )
    x, y, z = reg.physicalVolumeDict[det].position.eval()
    r, h = max(hpge.get_profile()[0]), max(hpge.get_profile()[1])

    # the microshroud is around the detector, on its axis
    assert (cyl.x, cyl.y) == pytest.approx((x, y))
    assert r < cyl.r < r + 5
    assert cyl.z_low < z
    assert z + h < cyl.z_high < z + h + 5

    lines = confine.get_lar_microshroud_confine_commands(reg)
    assert lines[:3] == [
        "/RMG/Generator/Confine Volume",
        "/RMG/Generator/Confinement/SamplingMode IntersectPhysicalWithGeometrical",
        "/RMG/Generator/Confinement/Physical/AddVolume liquid_argon",
    ]
    assert lines.count(
        "/RMG/Generator/Confinement/Geometrical/AddSolid Cylinder"
    ) == len(cylinders)
    assert (
        f"/RMG/Generator/Confinement/Geometrical/Cylinder/OuterRadius {cyl.r} mm"
        in lines
    )

    with pytest.raises(ValueError):
        confine.get_lar_microshroud_confine_commands(test_generate_gdml)


@pytest.mark.parametrize(
    ("pieces", "error"),
    [
        ([("bottom", "box", (0, 0, 0), (0, 0, 0))], "is not a Tubs"),
        ([("wall", "tubs", (0, 0, 0), (0.1, 0, 0))], "is rotated"),
        (
            [
                ("wall", "tubs", (0, 0, 0), (0, 0, 0)),
                ("top", "tubs", (1, 0, 30), (0, 0, 0)),
            ],
            "not on one axis",
        ),
    ],
)
def test_get_microshroud_cylinders_invalid(pieces, error):
    g4 = pyg4ometry.geant4
    reg = g4.Registry()
    world = g4.LogicalVolume(
        g4.solid.Box("world", 1000, 1000, 1000, reg), "G4_Galactic", "world", reg
    )
    reg.setWorld(world)
    for piece, shape, pos, rot in pieces:
        name = f"hpge_assembly_microshroud_pen_V00000A_{piece}"
        if shape == "box":
            solid = g4.solid.Box(name, 10, 10, 1, reg)
        else:
            solid = g4.solid.Tubs(name, 40, 41, 20, 0, 2 * np.pi, reg)
        lv = g4.LogicalVolume(solid, "G4_Galactic", name, reg)
        g4.PhysicalVolume(list(rot), list(pos), lv, name, world, reg)

    with pytest.raises(ValueError, match=error):
        confine.get_microshroud_cylinders(reg)
