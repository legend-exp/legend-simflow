from __future__ import annotations

import sys
import types

import lh5
import numpy as np
import pyg4ometry
import pygeomhpges
import pygeomtools
import pytest
from lgdo import Array, Table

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


def test_borehole():
    meta = {
        "type": "icpc",
        "geometry": {
            "height_in_mm": 80,
            "borehole": {"radius_in_mm": 5, "depth_in_mm": 50},
            "taper": {"borehole": {"angle_in_deg": 45, "height_in_mm": 10}},
        },
    }
    bh = surface_vtx.get_borehole(meta)
    assert bh.r_bottom == 5
    assert bh.r_top == pytest.approx(15)
    assert (bh.z_bottom, bh.z_taper, bh.z_top) == (30, 70, 80)

    rho = np.array([4.9, 5.1, 5.1, 14.9, 4, 4])
    z = np.array([50, 50, 72, 80, 29, 81])
    assert surface_vtx.is_in_borehole(rho, z, bh).tolist() == [
        True,
        False,
        True,
        True,
        False,
        False,
    ]

    assert surface_vtx.get_borehole({"type": "bege", "geometry": {}}) is None
    meta["geometry"]["borehole"]["depth_in_mm"] = 0
    assert surface_vtx.get_borehole(meta) is None


def test_sample_hpge_segments(test_generate_gdml_file):
    reg = pyg4ometry.gdml.Reader(test_generate_gdml_file).getRegistry()
    hpge = None
    for d in pygeomtools.get_all_sensvols(reg):
        meta = pygeomtools.get_sensvol_metadata(reg, d)
        if meta is not None and meta.get("type") == "icpc":
            hpge = pygeomhpges.make_hpge(meta, registry=None)
            bh = surface_vtx.get_borehole(meta)
            break
    if hpge is None:
        pytest.skip("no ICPC detector in the test geometry")

    r, z = (np.asarray(a, dtype=float) for a in hpge.get_profile())
    s1, s2 = pygeomhpges.utils.get_line_segments(r, z)
    mid = (s1 + s2) / 2
    indices = np.flatnonzero(
        surface_vtx.is_in_borehole(mid[:, 0], mid[:, 1], bh, tol=1e-6)
        & (hpge.surface_area().magnitude > 0)
    )
    assert len(indices) > 0

    pos = surface_vtx.sample_hpge_segments(
        50_000, hpge, indices, np.random.default_rng(1)
    )
    rho, zp = np.hypot(pos[:, 0], pos[:, 1]), pos[:, 2]
    assert surface_vtx.is_in_borehole(rho, zp, bh, tol=1e-6).all()

    # by area: the bottom of the borehole against its walls
    area = hpge.surface_area(indices).magnitude
    flat = s1[indices, 1] == s2[indices, 1]
    on_bottom = np.isclose(zp, bh.z_bottom) & (rho < bh.r_bottom - 1e-6)
    assert on_bottom.mean() == pytest.approx(area[flat].sum() / area.sum(), abs=0.01)


def test_sample_lar_volumes_needs_microshrouds(test_generate_gdml_file):
    for region in ("microshroud", "between-shrouds"):
        with pytest.raises(ValueError, match="needs a geometry with microshrouds"):
            surface_vtx.sample_lar_volumes(
                test_generate_gdml_file, region, 100, np.random.default_rng()
            )


@pytest.fixture
def fake_remage(monkeypatch, test_generate_gdml_microshrouds):
    """Replace remage: the LAr points are uniform in the microshroud cylinders, widened by `margin` mm."""
    reg = pyg4ometry.gdml.Reader(test_generate_gdml_microshrouds).getRegistry()
    cylinders = list(confine.get_microshroud_cylinders(reg).values())

    def install(margin):
        def remage_run(macro, output, **_):
            n = int(next(m for m in macro if m.startswith("/run/beamOn")).split()[1])
            rng = np.random.default_rng(1)
            c = [cylinders[i] for i in rng.integers(len(cylinders), size=n)]
            r = np.array([x.r for x in c]) + margin
            rho, phi = r * np.sqrt(rng.random(n)), 2 * np.pi * rng.random(n)
            z_low = np.array([x.z_low for x in c]) - margin
            z_high = np.array([x.z_high for x in c]) + margin
            xyz = {
                "xloc": np.array([x.x for x in c]) + rho * np.cos(phi),
                "yloc": np.array([x.y for x in c]) + rho * np.sin(phi),
                "zloc": z_low + (z_high - z_low) * rng.random(n),
            }
            vtx = Table({k: Array(v, attrs={"units": "mm"}) for k, v in xyz.items()})
            lh5.write(vtx, "vtx", output)

        monkeypatch.setitem(
            sys.modules, "remage", types.SimpleNamespace(remage_run=remage_run)
        )

    return install


def _run_cli(gdml, out, population, lar_region, n_events=2_000, extra=()):
    surface_vtx.cli(
        [
            "--gdml",
            str(gdml),
            "--out-file",
            str(out),
            "--n-events",
            str(n_events),
            "--population",
            population,
            "--lar-region",
            lar_region,
            "--n-lar-points",
            "2e4",
            "--seed",
            "1",
            *extra,
        ]
    )


@pytest.mark.parametrize(
    ("population", "lar_region"),
    [
        ("hpge-surface", "microshroud"),
        ("hpge-surface", "minishroud"),
        ("microshroud-surface", "between-shrouds"),
    ],
)
def test_cli_fake_remage(
    fake_remage, test_generate_gdml_microshrouds, tmp_path, population, lar_region
):
    fake_remage(margin=5)
    out = tmp_path / "vtx.lh5"
    _run_cli(test_generate_gdml_microshrouds, out, population, lar_region)

    volumes = lh5.read("vtx/lar_volumes", out).view_as("pd")
    assert volumes.n_vertices.sum() == 2_000
    assert (volumes.lar_volume > 0).any()
    assert ("n_vertices_borehole" in volumes.columns) == (population == "hpge-surface")
    assert len(lh5.read("vtx/pos", out).xloc) == 2_000


def test_cli_no_lar(fake_remage, test_generate_gdml_microshrouds, tmp_path):
    # all the LAr points inside the microshrouds: none between the shrouds
    fake_remage(margin=-1)
    with pytest.raises(RuntimeError, match="no LAr in the region"):
        _run_cli(
            test_generate_gdml_microshrouds,
            tmp_path / "vtx.lh5",
            "microshroud-surface",
            "between-shrouds",
        )


def test_cli_no_point_test(
    fake_remage, monkeypatch, test_generate_gdml_microshrouds, tmp_path
):
    fake_remage(margin=5)

    def no_point_test(self, coords, tol=1e-11):
        raise NotImplementedError

    monkeypatch.setattr(pygeomhpges.HPGe, "is_inside", no_point_test)
    with pytest.raises(ValueError, match="no HPGe detector lies entirely"):
        _run_cli(
            test_generate_gdml_microshrouds,
            tmp_path / "vtx.lh5",
            "hpge-surface",
            "microshroud",
        )


@pytest.mark.parametrize(
    ("population", "surface_type"),
    [("microshroud-surface", "nplus"), ("hpge-surface", "pplus")],
)
def test_cli_surface_type(tmp_path, population, surface_type):
    with pytest.raises(SystemExit):
        _run_cli(
            "geom.gdml",
            tmp_path / "vtx.lh5",
            population,
            "microshroud",
            extra=("--surface-type", surface_type),
        )


@pytest.mark.needs_remage
@pytest.mark.parametrize(
    ("population", "lar_region"),
    [
        ("hpge-surface", "microshroud"),
        ("hpge-surface", "minishroud"),
        ("microshroud-surface", "between-shrouds"),
    ],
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
    if population == "hpge-surface":
        # the borehole LAr is part of the LAr of the detector, its decays are
        # on the borehole surfaces
        assert np.all(volumes.lar_volume_borehole <= volumes.lar_volume)
        bh = volumes.lar_volume_borehole > 0
        assert bh.any()
        frac = volumes.lar_volume_borehole[bh] / volumes.lar_volume[bh]
        expected_bh = volumes.n_vertices[bh] * frac
        var = volumes.n_vertices[bh] * frac * (1 - frac)
        chi2_bh = ((volumes.n_vertices_borehole[bh] - expected_bh) ** 2 / var).sum()
        assert chi2_bh / bh.sum() < 3
    else:
        assert "n_vertices_borehole" not in volumes.columns

    if lar_region == "microshroud":
        # about 47 cm³ of LAr in each microshroud of the public geometry
        assert volumes.lar_volume[with_micro].mean() == pytest.approx(47, rel=0.1)
        chi2 = ((volumes.n_vertices[with_micro] - expected) ** 2 / expected).sum()
        assert chi2 / with_micro.sum() < 2
    elif lar_region == "between-shrouds":
        # the LAr of the detectors without microshroud is left out
        assert volumes.n_vertices[~with_micro].sum() == 0

    pos = lh5.read("vtx/pos", out)
    assert pos.xloc.attrs["units"] == "mm"
    xyz = np.column_stack([pos[k].nda for k in ("xloc", "yloc", "zloc")])
    assert len(xyz) == n_events

    if population == "hpge-surface":
        # only the decays from the borehole LAr are on the borehole surfaces
        for d, info in pygeomtools.get_all_sensvols(reg).items():
            meta = pygeomtools.get_sensvol_metadata(reg, d)
            if meta is None or meta.get("type") != "icpc":
                continue
            local = xyz - np.array(reg.physicalVolumeDict[d].position.eval())
            on_bh = surface_vtx.is_in_borehole(
                np.hypot(local[:, 0], local[:, 1]),
                local[:, 2],
                surface_vtx.get_borehole(meta),
                tol=1e-6,
            )
            row = volumes.uid == info.uid
            assert on_bh.sum() == volumes.n_vertices_borehole[row].item()

    if lar_region == "minishroud":
        return

    # the vertices are on or inside the cylinders of the microshrouds
    inside = np.zeros(len(xyz), dtype=bool)
    for c in cylinders.values():
        inside |= (
            (np.hypot(xyz[:, 0] - c.x, xyz[:, 1] - c.y) <= c.r + 1e-6)
            & (xyz[:, 2] >= c.z_low - 1e-6)
            & (xyz[:, 2] <= c.z_high + 1e-6)
        )
    assert inside.all()
