from __future__ import annotations

import lh5
import numpy as np
import pyg4ometry
import pygeomtools
import pytest

from legendsimflow import confine, surface_vtx


def test_assign_lar_points():
    hpges = {
        "A": {"x": 0, "y": 0, "r": 10, "z_low": 0, "z_high": 10},
        "B": {"x": 0, "y": 0, "r": 10, "z_low": 20, "z_high": 30},
    }
    micro = {"B": {"x": 0, "y": 0, "r": 12, "z_low": 18, "z_high": 32}}
    xyz = np.array(
        [
            [11, 0, 5],  # beside A
            [0, 0, 14],  # between the two, closer to A
            [0, 11, 25],  # beside B, in its microshroud
            [0, 13, 25],  # beside B, outside its microshroud
        ]
    )
    closest, in_micro = surface_vtx.assign_lar_points(xyz, hpges, micro, chunk_size=3)
    assert closest.tolist() == [0, 0, 1, 1]
    assert in_micro.tolist() == [-1, -1, 1, -1]


def test_sample_cylinder_surface():
    cyl = {"x": 1, "y": 2, "r": 3, "z_low": 4, "z_high": 10}
    pos = surface_vtx.sample_cylinder_surface(100_000, cyl, np.random.default_rng(1))

    rho = np.hypot(pos[:, 0] - 1, pos[:, 1] - 2)
    on_side = np.isclose(rho, 3)
    on_face = np.isclose(pos[:, 2], 4) | np.isclose(pos[:, 2], 10)
    assert np.all(on_side | on_face)
    assert np.all((rho <= 3 + 1e-9) & (pos[:, 2] >= 4) & (pos[:, 2] <= 10))

    # side wall 2 pi r h, faces 2 pi r^2
    assert on_side.mean() == pytest.approx(6 / 9, abs=0.01)
    # uniform on the faces: half of the points within r / sqrt(2)
    assert (rho[on_face & ~on_side] < 3 / np.sqrt(2)).mean() == pytest.approx(
        0.5, abs=0.02
    )


def test_sample_lar_volumes_needs_microshrouds(test_generate_gdml_file):
    for region in ("microshroud", "between-shrouds"):
        with pytest.raises(ValueError, match="needs a geometry with microshrouds"):
            surface_vtx.sample_lar_volumes(
                test_generate_gdml_file, region, 100, np.random.default_rng()
            )


@pytest.mark.needs_remage
@pytest.mark.parametrize(
    ("population", "lar_region"),
    [("hpge-surface", "microshroud"), ("microshroud-surface", "between-shrouds")],
)
def test_cli(test_generate_gdml_microshrouds, tmp_path, population, lar_region):
    out = tmp_path / "vtx.lh5"
    n_events = 20_000
    surface_vtx.cli(
        [
            "--gdml",
            str(test_generate_gdml_microshrouds),
            "--out-file",
            str(out),
            "--n-events",
            str(n_events),
            "--population",
            population,
            "--lar-region",
            lar_region,
            "--n-lar-points",
            "2e5",
            "--seed",
            "1",
        ]
    )

    reg = pyg4ometry.gdml.Reader(test_generate_gdml_microshrouds).getRegistry()
    cylinders = confine.get_microshroud_cylinders(reg)

    volumes = lh5.read("vtx/lar_volumes", out).view_as("pd")
    assert volumes.n_vertices.sum() == n_events
    assert lh5.read("vtx/lar_volumes", out).attrs["lar_region"] == lar_region

    # each detector with a microshroud has LAr, its decays follow it
    with_micro = volumes.uid.isin(
        [pygeomtools.get_all_sensvols(reg)[d].uid for d in cylinders]
    )
    assert np.all(volumes.lar_volume[with_micro] > 0)
    expected = (
        n_events * volumes.lar_volume[with_micro] / volumes.lar_volume[with_micro].sum()
    )
    if lar_region == "microshroud":
        # about 47 cm³ of LAr in each microshroud of the public geometry
        assert volumes.lar_volume[with_micro].mean() == pytest.approx(47, rel=0.1)
        chi2 = ((volumes.n_vertices[with_micro] - expected) ** 2 / expected).sum()
        assert chi2 / with_micro.sum() < 2
    else:
        # the LAr of the detectors without microshroud is left out
        assert volumes.n_vertices[~with_micro].sum() == 0

    pos = lh5.read("vtx/pos", out)
    assert pos.xloc.attrs["units"] == "mm"
    xyz = np.column_stack([pos[k].nda for k in ("xloc", "yloc", "zloc")])
    assert len(xyz) == n_events

    # the vertices are on or inside the cylinders of the microshrouds
    inside = np.zeros(len(xyz), dtype=bool)
    for c in cylinders.values():
        inside |= (
            (np.hypot(xyz[:, 0] - c.x, xyz[:, 1] - c.y) <= c.r + 1e-6)
            & (xyz[:, 2] >= c.z_low - 1e-6)
            & (xyz[:, 2] <= c.z_high + 1e-6)
        )
    assert inside.all()
