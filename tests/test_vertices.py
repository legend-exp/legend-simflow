from __future__ import annotations

import awkward as ak
import lh5
import numpy as np
import pytest
from lgdo import Array, Table, VectorOfVectors

from legendsimflow import vertices


def _write_table(path, name, fields):
    lh5.write(
        Table({k: Array(np.asarray(v), attrs=a) for k, (v, a) in fields.items()}),
        name,
        str(path),
        wo_mode="append",
    )


def _write_vtx(path):
    # event 1 has two primary vertices at the same position
    _write_table(
        path,
        "vtx",
        {
            "evtid": ([1, 0, 1, 2], {}),
            "time": ([0.0, 1.0, 0.0, 2.0], {"units": "ns"}),
            "xloc": ([0.1, 0.0, 0.1, 0.2], {"units": "m"}),
            "yloc": ([0.0, 0.0, 0.0, 0.0], {"units": "m"}),
            "zloc": ([0.0, 0.0, 0.0, 0.0], {"units": "m"}),
            "n_part": ([1, 1, 1, 1], {}),
        },
    )


def _write_particles(path):
    _write_table(
        path,
        "particles",
        {
            "evtid": ([1, 0, 1, 2], {}),
            "vertexid": ([0, 0, 0, 0], {}),
            "particle": ([11, 22, 11, 22], {}),
            "ekin": ([1.0, 2.0, 0.5, 3.0], {"units": "MeV"}),
        },
    )


def test_read_primaries(tmp_path):
    stp = tmp_path / "stp.lh5"
    _write_vtx(stp)
    _write_particles(stp)

    prim = vertices.read_primaries(stp)
    assert prim.fields == ["evtid", "xloc", "yloc", "zloc", "time", "energy"]
    assert prim.evtid.tolist() == [0, 1, 2]
    assert np.allclose(prim.xloc, [0, 100, 200])
    assert np.allclose(prim.time, [1, 0, 2])
    assert prim.energy.tolist() == [[2000], [1000, 500], [3000]]


def test_read_primaries_without_particles(tmp_path):
    stp = tmp_path / "stp.lh5"
    _write_vtx(stp)

    prim = vertices.read_primaries(stp)
    assert "energy" not in prim.fields
    assert np.allclose(prim.xloc, [0, 100, 200])


def test_read_primaries_without_tables(tmp_path):
    # remage writes neither table with /RMG/Output/Vertex/SkipPrimaryVertexOutput
    stp = tmp_path / "stp.lh5"
    _write_table(stp, "stp/det1", {"evtid": ([0], {})})
    assert vertices.read_primaries(stp) is None


def test_read_primaries_without_vertices(tmp_path):
    stp = tmp_path / "stp.lh5"
    _write_table(stp, "vtx", {"evtid": ([0, 1], {})})
    assert vertices.read_primaries(stp) is None

    _write_particles(stp)
    prim = vertices.read_primaries(stp)
    assert prim.fields == ["evtid", "energy"]


def test_match_primaries(tmp_path):
    stp = tmp_path / "stp.lh5"
    _write_vtx(stp)
    _write_particles(stp)
    prim = vertices.read_primaries(stp)

    # several events can come from the same primary
    matched = vertices.match_primaries(prim, np.array([2, 0, 0]))
    assert matched.evtid.tolist() == [2, 0, 0]
    assert ak.flatten(matched.energy).tolist() == [3000, 2000, 2000]

    with pytest.raises(ValueError, match="no primary vertex"):
        vertices.match_primaries(prim, np.array([0, 5]))


def test_primaries_follow_tcm_rows(tmp_path):
    stp = tmp_path / "stp.lh5"
    _write_table(stp, "stp/det1", {"evtid": ([0, 3, 3, 7], {})})
    _write_table(stp, "stp/det2", {"evtid": ([3, 5], {})})
    # rows: event 0; event 3 in both detectors; event 5; a later time window of
    # event 3; event 7
    tcm = Table(
        {
            "table_key": VectorOfVectors([[1], [1, 2], [2], [1], [1]]),
            "row_in_table": VectorOfVectors([[0], [1, 0], [1], [2], [3]]),
        }
    )
    lh5.write(tcm, "tcm", str(stp), wo_mode="append")
    _write_table(
        stp,
        "vtx",
        {
            "evtid": ([7, 5, 3, 0], {}),
            "time": ([0.0, 0.0, 0.0, 0.0], {"units": "ns"}),
            "xloc": ([0.7, 0.5, 0.3, 0.0], {"units": "m"}),
            "yloc": ([0.0, 0.0, 0.0, 0.0], {"units": "m"}),
            "zloc": ([0.0, 0.0, 0.0, 0.0], {"units": "m"}),
        },
    )

    uids = {1: "det1", 2: "det2"}
    prim = vertices.read_primaries(stp)

    evtid = vertices.read_evtid_by_tcm(stp, uids, 0, 5)
    assert evtid.tolist() == [0, 3, 5, 3, 7]
    assert np.allclose(
        vertices.match_primaries(prim, evtid).xloc, [0, 300, 500, 300, 700]
    )

    # a range of rows, as for a run partition or a chunk
    evtid = vertices.read_evtid_by_tcm(stp, uids, 2, 2)
    assert evtid.tolist() == [5, 3]
    assert np.allclose(vertices.match_primaries(prim, evtid).xloc, [500, 300])


def test_read_primaries_different_events(tmp_path):
    stp = tmp_path / "stp.lh5"
    _write_vtx(stp)
    _write_table(
        stp,
        "particles",
        {"evtid": ([0, 1], {}), "ekin": ([1.0, 2.0], {"units": "MeV"})},
    )

    with pytest.raises(ValueError, match="different events"):
        vertices.read_primaries(stp)


def test_build_vtx_table(tmp_path):
    stp = tmp_path / "stp.lh5"
    _write_table(stp, "stp/det1", {"evtid": ([2, 0, 1], {})})
    tcm = Table(
        {
            "table_key": VectorOfVectors([[1], [1], [1]]),
            "row_in_table": VectorOfVectors([[0], [1], [2]]),
        }
    )
    lh5.write(tcm, "tcm", str(stp), wo_mode="append")
    _write_vtx(stp)
    _write_particles(stp)

    prim = vertices.read_primaries(stp)
    vtx = vertices.build_vtx_table(prim, stp, {1: "det1"}, 1, 2)

    assert sorted(vtx.keys()) == ["energy", "time", "xloc", "yloc", "zloc"]
    assert len(vtx) == 2
    # rows 1 and 2 of the TCM: events 0 and 1
    assert np.allclose(vtx.xloc.nda, [0, 100])
    assert vtx.xloc.attrs["units"] == "mm"
    assert vtx.time.attrs["units"] == "ns"
    assert vtx.energy.attrs["units"] == "keV"
    assert ak.to_list(vtx.energy.view_as("ak")) == [[2000], [1000, 500]]

    # without the particles table there is no energy field
    stp2 = tmp_path / "stp2.lh5"
    _write_table(stp2, "stp/det1", {"evtid": ([2, 0, 1], {})})
    lh5.write(tcm, "tcm", str(stp2), wo_mode="append")
    _write_vtx(stp2)
    vtx = vertices.build_vtx_table(
        vertices.read_primaries(stp2), stp2, {1: "det1"}, 0, 3
    )
    assert sorted(vtx.keys()) == ["time", "xloc", "yloc", "zloc"]
    assert np.allclose(vtx.xloc.nda, [200, 0, 100])


def test_read_primaries_without_time(tmp_path):
    stp = tmp_path / "stp.lh5"
    _write_table(
        stp,
        "vtx",
        {
            "evtid": ([0], {}),
            "xloc": ([0.1], {"units": "m"}),
            "yloc": ([0.0], {"units": "m"}),
            "zloc": ([0.0], {"units": "m"}),
        },
    )
    prim = vertices.read_primaries(stp)
    assert prim.fields == ["evtid", "xloc", "yloc", "zloc"]
