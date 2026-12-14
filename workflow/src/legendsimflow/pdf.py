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
"""Probability density functions (PDFs) of the pdf tier.

- the output struct of the pdf tier, and reading the sum of its categories.
  The categories are defined in :mod:`legendsimflow.selections`.
- spectra on a grid of parameters, in the layout Refit.jl reads as a
  generalised histogram.
- the energy of the HPGe hits for other dead-layer models.
"""

from __future__ import annotations

import functools
import itertools
import logging
import operator
import re
from collections.abc import Callable, Iterable, Mapping, Sequence
from fnmatch import fnmatch
from pathlib import Path

import awkward as ak
import h5py
import hist
import lh5
import numpy as np
from lgdo import Histogram, Scalar, Struct

from .selections import (
    aoe_categories,
    aoe_flags,
    fccd_categories,
    has_hpge_multiplicity,
    is_hpge_hit_above_thr,
    is_spms_coincident,
    lar_categories,
    one_hit,
)

log = logging.getLogger(__name__)


def build_pdf_grid(
    pdf: Callable[
        [dict[str, float]], hist.Hist | Histogram | Mapping[str, hist.Hist | Histogram]
    ],
    axes: Mapping[str, tuple[float, float, float]],
) -> Struct | dict[str, Struct]:
    """Evaluate a PDF at every point of an evenly spaced grid of parameters.

    The result is an LGDO struct that Refit.jl reads as a generalised histogram:
    a ``grid_info`` struct with the name and the ``first``, ``last`` and ``step`` values of each
    parameter (``axis_0``, ``axis_1``, ...), and a ``grid`` struct with the
    histogram of each grid point at ``grid/<name0>_<i>/<name1>_<j>/...``,
    nested in the order of `axes`, with indices counted from 0. Write it with
    ``lh5.write``.

    Parameters
    ----------
    pdf
        function of the parameter values, given as a dictionary ``{name:
        value}``, that returns the histogram at this grid point, or a dictionary
        of histograms ``{key: histogram}`` to build several PDFs in one scan.
        The histograms of a PDF must have the same binning at all grid points
        and hold raw counts, from the same number of simulated primaries.
    axes
        for each parameter, in the order of the grid axes, its ``(first, last,
        step)`` values.

    Returns
    -------
    the grid, or a dictionary ``{key: grid}`` if `pdf` returns a dictionary.

    Examples
    --------
    >>> grid = build_pdf_grid(pdf, {"fccd_sigma": (-5, 5, 1), "dlf": (0, 1, 0.25)})
    >>> lh5.write(grid, "pdf_grid/mul1/all", "grid.lh5")
    """
    grid_info = Struct()
    values = {}
    for d, (name, (first, last, step)) in enumerate(axes.items()):
        values[name] = grid_axis_values(first, last, step)
        grid_info.add_field(f"axis_{d}/name", Scalar(name))
        for key, value in (("first", first), ("last", last), ("step", step)):
            grid_info.add_field(f"axis_{d}/values/{key}", Scalar(float(value)))

    grids = {}
    for idx in itertools.product(*(range(len(v)) for v in values.values())):
        hists = pdf(
            {name: float(values[name][i]) for name, i in zip(values, idx, strict=True)}
        )
        if not isinstance(hists, Mapping):
            hists = {None: hists}

        point = "/".join(f"{name}_{i}" for name, i in zip(values, idx, strict=True))
        for key, h in hists.items():
            if key not in grids:
                grids[key] = Struct({"grid_info": grid_info, "grid": Struct()})
            grids[key]["grid"].add_field(
                point, h if isinstance(h, Histogram) else Histogram(h)
            )

    for grid in grids.values():
        validate_grid(grid)

    # one grid if pdf returns one histogram
    return grids.get(None, grids)


def grid_axis_values(first: float, last: float, step: float) -> np.ndarray:
    """Return the values of a grid axis of :func:`build_pdf_grid`."""
    return first + step * np.arange(round((last - first) / step) + 1)


def validate_grid(grid: Struct) -> None:
    """Check a grid as returned by :func:`build_pdf_grid`.

    Raises a :class:`ValueError` if an axis does not go from ``first`` to
    ``last`` in whole steps, if a grid point has no histogram, or if the
    histograms have different binnings.

    Parameters
    ----------
    grid
        the grid, built or read from a file with ``lh5.read``.
    """
    n_values = {}
    for axis in grid["grid_info"].values():
        name = axis["name"].value
        name = name.decode() if isinstance(name, bytes) else name  # bytes when read
        first, last, step = (axis["values"][k].value for k in ("first", "last", "step"))
        n_values[name] = round((last - first) / step) + 1
        if n_values[name] < 2 or not np.isclose(
            first + (n_values[name] - 1) * step, last
        ):
            msg = f"axis {name} does not go from {first} to {last} in steps of {step}"
            raise ValueError(msg)

    edges = None
    for idx in itertools.product(*(range(n) for n in n_values.values())):
        point = "/".join(f"{name}_{i}" for name, i in zip(n_values, idx, strict=True))
        if point not in grid["grid"]:
            msg = f"grid point {point} has no histogram"
            raise ValueError(msg)

        point_edges = [ax.edges for ax in grid["grid"][point].binning]
        if edges is None:
            edges = point_edges
        elif len(point_edges) != len(edges) or not all(
            np.array_equal(a, b) for a, b in zip(point_edges, edges, strict=False)
        ):
            msg = f"the histogram at grid point {point} has a different binning"
            raise ValueError(msg)


def group_detectors(
    groups: Mapping[str, str] | None,
    detectors: Mapping[str, int],
    single_detectors: Sequence[str] = (),
) -> dict[str, np.ndarray]:
    """Return the IDs of the detectors in each group, plus the implicit ``all`` group.

    Parameters
    ----------
    groups
        the ``detector_groups`` setting of the pdf tier: group name to regular
        expression, matched against the detector names with
        :func:`re.fullmatch`.
    detectors
        detector name to ID: the UID in simulations, the rawid in data.
    single_detectors
        detector names that get a group of their own, named after the
        detector. A name missing from `detectors` gets an empty group.
    """
    groups = dict(groups or {})
    if groups.get("all", ".*") != ".*":
        log.warning(
            "detector_groups sets 'all' to %r; it will be overridden by the implicit all-detector group '.*'",
            groups["all"],
        )
    groups["all"] = ".*"

    if clash := sorted(set(groups) & set(single_detectors)):
        msg = f"detector groups {clash} have the name of a detector"
        raise ValueError(msg)

    group_ids = {}
    for name, pattern in groups.items():
        rgx = re.compile(pattern)
        matched = sorted(i for n, i in detectors.items() if rgx.fullmatch(n))
        if not matched:
            log.warning("detector group %r matches no detectors", name)
        group_ids[name] = np.asarray(matched, dtype=np.int64)
    for name in single_detectors:
        ids = [detectors[name]] if name in detectors else []
        group_ids[name] = np.asarray(ids, dtype=np.int64)
    return group_ids


def new_histograms(
    levels: Sequence[Mapping[str, str]], groups: Iterable[str]
) -> tuple[dict[tuple[str, ...], dict[str, hist.Hist]], hist.Hist]:
    """Return the empty histograms of the pdf tier.

    One energy histogram, 1 keV bins from 0 to 6000 keV, per combination of
    categories (one of each level of `levels`) and detector group, keyed by
    the combination and the group. And the 2D histogram of the
    multiplicity-2 events, with the same binning on both axes.

    Parameters
    ----------
    levels
        the category levels, see :func:`.selections.category_levels`.
    groups
        the detector group names.
    """
    # boost-histogram only provides Double (float64) storage
    histograms = {
        combo: {g: hist.new.Reg(6000, 0, 6000).Double() for g in groups}
        for combo in itertools.product(*levels)
    }
    mul2_hist = hist.new.Reg(6000, 0, 6000).Reg(6000, 0, 6000).Double()
    return histograms, mul2_hist


def fill_histograms(
    histograms: Mapping[tuple[str, ...], Mapping[str, hist.Hist]],
    energy: np.ndarray,
    detector: np.ndarray,
    in_category: Mapping[str, np.ndarray],
    group_ids: Mapping[str, np.ndarray],
) -> None:
    """Fill the histograms of :func:`new_histograms` with multiplicity-1 events.

    Parameters
    ----------
    histograms
        the histograms, by combination of categories and group.
    energy
        energy in keV of the hit of each event.
    detector
        ID of the detector of the hit of each event.
    in_category
        event mask of each category, see :mod:`legendsimflow.selections`.
    group_ids
        IDs of the detectors of each group, see :func:`group_detectors`.
    """
    # groups of one detector (there can be hundreds) take the events of their
    # detector from the events sorted by detector, instead of a mask each
    single = {g: ids[0] for g, ids in group_ids.items() if len(ids) == 1}
    in_group = {
        g: np.isin(detector, ids) for g, ids in group_ids.items() if len(ids) > 1
    }
    order = np.argsort(detector, kind="stable")
    energy_sorted = energy[order]
    detector_sorted = detector[order]
    events_of = {
        g: slice(*np.searchsorted(detector_sorted, [i, i + 1]))
        for g, i in single.items()
    }
    for combo, per_group in histograms.items():
        sel = np.ones(len(energy), dtype=bool)
        for c in combo:
            sel &= in_category[c]
        for g, mask in in_group.items():
            per_group[g].fill(energy[sel & mask])
        sel_sorted = sel[order]
        for g, events in events_of.items():
            per_group[g].fill(energy_sorted[events][sel_sorted[events]])


def fill_evt_histograms(
    histograms: Mapping[tuple[str, ...], Mapping[str, hist.Hist]],
    mul2_hist: hist.Hist,
    evt: ak.Array,
    group_ids: Mapping[str, np.ndarray],
    *,
    energy_thr_kev: float,
    aoe_model: str | None,
    lar_veto: tuple[int, float] | None = None,
    fccd: tuple[float, np.ndarray, np.ndarray] | None = None,
) -> None:
    """Select the events of the `evt` tier and fill the histograms of :func:`new_histograms`.

    Multiplicity-2 events fill `mul2_hist` with the lower and the higher hit
    energy. Multiplicity-1 events fill `histograms` by category (see
    :mod:`legendsimflow.selections`) and detector group, with
    :func:`fill_histograms`. The category levels must be those the histograms
    were made with.

    Parameters
    ----------
    histograms
        the energy histograms, by combination of categories and group.
    mul2_hist
        the 2D histogram of the multiplicity-2 events.
    evt
        events of the `evt` tier, simulated or data.
    group_ids
        IDs of the detectors of each group, see :func:`group_detectors`.
    energy_thr_kev
        hit energy threshold in keV.
    aoe_model
        the A/E model, see :func:`.selections.aoe_model`. `None`: no A/E level.
    lar_veto
        SiPM multiplicity threshold and photoelectron sum threshold of the LAr
        veto, see :func:`.selections.is_spms_coincident`. `None`: no LAr level.
    fccd
        energy threshold in keV of the FCCD tag, then the sorted detector UIDs
        and their FCCD in mm from :func:`.selections.fccd_by_uid`. `None`: no
        FCCD level.
    """
    is_hit = is_hpge_hit_above_thr(evt, energy_thr_kev)
    energy_m2 = evt.geds.energy[is_hit][
        has_hpge_multiplicity(evt, 2, None, energy_thr_kev)
    ]
    mul2_hist.fill(ak.min(energy_m2, axis=-1), ak.max(energy_m2, axis=-1))

    # multiplicity-1 events have exactly one hit above threshold
    evt_m1 = evt[has_hpge_multiplicity(evt, 1, None, energy_thr_kev)]
    hit = one_hit(evt_m1, energy_thr_kev)
    energy = ak.to_numpy(hit.energy)
    detector = ak.to_numpy(hit.rawid)

    # event masks of the categories of all levels
    in_category = {}
    if lar_veto is not None:
        in_category |= lar_categories(is_spms_coincident(evt_m1, *lar_veto))
    if aoe_model is not None:
        in_category |= aoe_categories(*aoe_flags(evt_m1, aoe_model, energy_thr_kev))
    if fccd is not None:
        fccd_thr, sorted_uids, fccd_mm = fccd
        fccd_of_hit = fccd_mm[np.searchsorted(sorted_uids, detector)]
        in_category |= fccd_categories(evt_m1, fccd_of_hit, fccd_thr, energy_thr_kev)

    fill_histograms(histograms, energy, detector, in_category, group_ids)


def mul1_hits(
    energy: np.ndarray,
    hit_evt: np.ndarray,
    is_good: np.ndarray,
    energy_thr_kev: float,
) -> np.ndarray:
    """Return the indices of the one hit above threshold of the multiplicity-1 events.

    The same selection as :func:`.selections.has_hpge_multiplicity` and
    :func:`.selections.one_hit`, on flat arrays with one entry per HPGe hit, so
    that it can be repeated quickly for recomputed energies.

    Parameters
    ----------
    energy
        energy in keV of each hit.
    hit_evt
        index of the event of each hit.
    is_good
        whether the detector of each hit is ON (``geds.quality.is_good_channel``).
    energy_thr_kev
        hit energy threshold in keV.
    """
    above_thr = energy > energy_thr_kev
    multiplicity = np.bincount(hit_evt, weights=above_thr)
    n_not_good = np.bincount(hit_evt, weights=above_thr & ~is_good)
    return np.flatnonzero(
        above_thr & (multiplicity[hit_evt] == 1) & (n_not_good[hit_evt] == 0)
    )


def piecewise_linear_activeness(
    distance: np.ndarray, fccd_mm: np.ndarray | float, dlf: float
) -> np.ndarray:
    """Return the charge-collection efficiency of energy depositions near the n+ surface.

    Same model as :func:`reboost.math.functions.piecewise_linear_activeness`,
    but with one FCCD per deposition: 0 up to ``dlf * fccd_mm`` from the
    surface, rising linearly to 1 at `fccd_mm`, and 1 beyond.

    Parameters
    ----------
    distance
        distance of each deposition to the n+ surface in mm.
    fccd_mm
        FCCD in mm, for each deposition or for all.
    dlf
        dead layer fraction, the fraction of the FCCD that is fully inactive.
    """
    dead = fccd_mm * dlf
    with np.errstate(divide="ignore", invalid="ignore"):
        act = np.clip((distance - dead) / (fccd_mm - dead), 0, 1)
    # 0/0 only at the inner edge of a dead layer as thick as the FCCD
    return np.nan_to_num(act, nan=0.0, copy=False)


def flatten_surface_steps(geds: ak.Array, uids: np.ndarray) -> dict[str, np.ndarray]:
    """Return the HPGe depositions near the n+ surface as flat arrays.

    The hits are numbered in the order of ``ak.flatten(geds.energy)``.

    Parameters
    ----------
    geds
        HPGe hits of the `evt` tier, with the ``surface`` subtable.
    uids
        sorted detector UIDs.

    Returns
    -------
    ``energy_bulk`` (keV), one entry per hit, and one entry per deposition:
    ``hit`` (the number of its hit), ``det`` (the index of its detector in
    `uids`), ``edep`` (keV) and ``distance`` (to the n+ surface, mm).
    """
    surface = geds.surface
    n_steps = ak.to_numpy(ak.flatten(ak.num(surface.edep, axis=-1)))
    hit = np.repeat(np.arange(len(n_steps)), n_steps)
    hit_det = np.searchsorted(uids, ak.to_numpy(ak.flatten(geds.rawid)))
    return {
        "energy_bulk": ak.to_numpy(ak.flatten(surface.energy_bulk)),
        "hit": hit,
        "det": hit_det[hit],
        "edep": ak.to_numpy(ak.flatten(surface.edep, axis=None)),
        "distance": ak.to_numpy(ak.flatten(surface.distance_to_nplus, axis=None)),
    }


def collected_energy(
    steps: Mapping[str, np.ndarray], fccd_mm: np.ndarray, dlf: float
) -> np.ndarray:
    """Return the energy (keV) collected from each HPGe hit, before smearing.

    The collected energy is ``energy_bulk`` plus the depositions near the n+
    surface weighted by their activeness (see
    :func:`piecewise_linear_activeness`). For another dead-layer model, the
    energy of a hit is its nominal (smeared) energy plus the change of its
    collected energy, so the smearing of each hit is kept.

    Parameters
    ----------
    steps
        the depositions near the n+ surface, from :func:`flatten_surface_steps`.
    fccd_mm
        FCCD in mm of each detector, in the order of the UIDs given to
        :func:`flatten_surface_steps`.
    dlf
        dead layer fraction.
    """
    act = piecewise_linear_activeness(steps["distance"], fccd_mm[steps["det"]], dlf)
    return steps["energy_bulk"] + np.bincount(
        steps["hit"], weights=steps["edep"] * act, minlength=len(steps["energy_bulk"])
    )


def fccd_layer_energy(
    steps: Mapping[str, np.ndarray], fccd_mm: np.ndarray
) -> np.ndarray:
    """Return the energy (keV) deposited in the FCCD layer by each HPGe hit.

    The per-hit version of the energy of :func:`.selections.fccd_categories`:
    the sum of the depositions closer to the n+ surface than the FCCD, before
    the dead-layer model.

    Parameters
    ----------
    steps
        the depositions near the n+ surface, from :func:`flatten_surface_steps`.
    fccd_mm
        FCCD in mm of each detector, in the order of the UIDs given to
        :func:`flatten_surface_steps`.
    """
    in_fccd = steps["distance"] < fccd_mm[steps["det"]]
    return np.bincount(
        steps["hit"],
        weights=steps["edep"] * in_fccd,
        minlength=len(steps["energy_bulk"]),
    )


def dead_layer_models(
    axes: Mapping[str, Sequence[float]],
    fccd_mm: np.ndarray,
    fccd_unc_mm: np.ndarray,
    fccd_range_mm: tuple[float, float],
) -> dict[tuple[float, float], np.ndarray]:
    """Return the FCCD in mm of each detector at each point of a grid of dead-layer models.

    The FCCD of a detector is its nominal FCCD plus ``fccd_sigma`` times its
    positive (for ``fccd_sigma >= 0``) or negative uncertainty, limited to
    `fccd_range_mm`. With an ``fccd_in_mm`` axis instead of ``fccd_sigma``,
    every detector has the FCCD of the axis, which must not exceed the upper
    limit of `fccd_range_mm`.

    Parameters
    ----------
    axes
        the ``(first, last, step)`` values of the ``fccd_sigma`` (or
        ``fccd_in_mm``) and ``dlf`` (dead layer fraction) axes, as for
        :func:`build_pdf_grid`.
    fccd_mm
        nominal FCCD in mm of each detector.
    fccd_unc_mm
        negative and positive FCCD uncertainty in mm of each detector, of
        shape ``(n_detectors, 2)``, see :func:`.selections.fccd_by_uid`.
    fccd_range_mm
        smallest and largest FCCD in mm.

    Returns
    -------
    the FCCD of each detector, by ``(fccd_sigma, dlf)`` or ``(fccd_in_mm, dlf)``.
    """
    if "fccd_in_mm" in axes:
        fccd_values = grid_axis_values(*axes["fccd_in_mm"])
        if fccd_values.max() > fccd_range_mm[1]:
            msg = f"the FCCD of the grid exceeds {fccd_range_mm[1]} mm"
            raise ValueError(msg)
        models = {}
        for fccd, dlf in itertools.product(fccd_values, grid_axis_values(*axes["dlf"])):
            models[(float(fccd), float(dlf))] = np.full_like(fccd_mm, fccd)
        return models

    models = {}
    for sigma, dlf in itertools.product(
        grid_axis_values(*axes["fccd_sigma"]), grid_axis_values(*axes["dlf"])
    ):
        unc = fccd_unc_mm[:, 1] if sigma >= 0 else fccd_unc_mm[:, 0]
        models[(float(sigma), float(dlf))] = np.clip(
            fccd_mm + sigma * unc, *fccd_range_mm
        )
    return models


def fill_dead_layer_histograms(
    histograms: Mapping[
        tuple[float, float], Mapping[tuple[str, ...], Mapping[str, hist.Hist]]
    ],
    models: Mapping[tuple[float, float], np.ndarray],
    evt: ak.Array,
    group_ids: Mapping[str, np.ndarray],
    *,
    uids: np.ndarray,
    fccd_mm: np.ndarray,
    dlf: float,
    energy_thr_kev: float,
    aoe_model: str | None,
    lar_veto: tuple[int, float] | None = None,
    fccd_thr_kev: float | None = None,
) -> None:
    """Fill the multiplicity-1 histograms of each dead-layer model with simulated events.

    For each model, the energy of each hit is its nominal (smeared) energy
    plus the change of its collected energy (see :func:`collected_energy`).
    The energy threshold, the multiplicity and the FCCD tag are computed again
    from this energy. The LAr and A/E categories do not change with the model.

    Parameters
    ----------
    histograms
        the energy histograms of :func:`new_histograms` of each model, by
        grid point, as `models`.
    models
        the FCCD in mm of each detector for each model, see
        :func:`dead_layer_models`.
    evt
        simulated events of the `evt` tier, with the ``geds.surface`` subtable.
    group_ids
        IDs of the detectors of each group, see :func:`group_detectors`.
    uids
        sorted detector UIDs, the order of the detectors in `fccd_mm` and
        `models`.
    fccd_mm
        FCCD in mm of each detector in the nominal model, the one `evt` was
        built with.
    dlf
        dead layer fraction of the nominal model.
    energy_thr_kev
        hit energy threshold in keV.
    aoe_model
        the A/E model, see :func:`.selections.aoe_model`. `None`: no A/E level.
    lar_veto
        SiPM multiplicity threshold and photoelectron sum threshold of the LAr
        veto, see :func:`.selections.is_spms_coincident`. `None`: no LAr level.
    fccd_thr_kev
        energy threshold in keV of the FCCD tag. `None`: no FCCD level.
    """

    def flat(field):
        return ak.to_numpy(ak.flatten(field))

    # one entry per hit
    hit_evt = np.repeat(np.arange(len(evt)), ak.to_numpy(ak.num(evt.geds.energy)))
    energy_nominal = flat(evt.geds.energy)
    detector = flat(evt.geds.rawid)
    is_good = flat(evt.geds.quality.is_good_channel)

    in_category = {}
    if lar_veto is not None:
        lar = lar_categories(is_spms_coincident(evt, *lar_veto))
        in_category |= {k: v[hit_evt] for k, v in lar.items()}
    if aoe_model is not None:
        psd = evt.geds.psd
        aoe = psd[aoe_model]
        in_category |= aoe_categories(
            flat(psd.is_good & aoe.has_aoe),
            flat(aoe.is_single_site),
            flat(aoe.is_high_aoe) if aoe_model == "pulse_lib" else None,
        )

    steps = flatten_surface_steps(evt.geds, uids)
    collected_nominal = collected_energy(steps, fccd_mm, dlf)
    for point, model_fccd_mm in models.items():
        energy = energy_nominal + (
            collected_energy(steps, model_fccd_mm, point[1]) - collected_nominal
        )
        m1 = mul1_hits(energy, hit_evt, is_good, energy_thr_kev)
        in_category_m1 = {k: v[m1] for k, v in in_category.items()}
        if fccd_thr_kev is not None:
            tagged = fccd_layer_energy(steps, model_fccd_mm)[m1] > fccd_thr_kev
            in_category_m1 |= {"is_fccd_tagged": tagged, "not_fccd_tagged": ~tagged}
        fill_histograms(
            histograms[point],
            energy[m1],
            detector[m1],
            in_category_m1,
            group_ids,
        )


def format_dead_layer_grids(
    histograms: Mapping[
        tuple[float, float], Mapping[tuple[str, ...], Mapping[str, hist.Hist]]
    ],
    levels: Sequence[Mapping[str, str]],
    axes: Mapping[str, Sequence[float]],
) -> Struct:
    """Return the histograms of the dead-layer models as the ``pdf_morph`` struct.

    Each path of ``mul1`` of :func:`format_pdf_struct` holds a grid of
    :func:`build_pdf_grid`, with the axes ``fccd_sigma`` (or ``fccd_in_mm``)
    and ``dlf``.

    Parameters
    ----------
    histograms
        the energy histograms of each model, see
        :func:`fill_dead_layer_histograms`.
    levels
        the category levels, see :func:`.selections.category_levels`.
    axes
        the grid axes, as for :func:`dead_layer_models`.
    """
    names = ("fccd_in_mm" if "fccd_in_mm" in axes else "fccd_sigma", "dlf")

    def pdfs(pars):
        point = histograms[tuple(pars[name] for name in names)]
        struct = format_pdf_struct(point, levels)
        return {
            path: struct[path]
            for combo, per_group in point.items()
            for path in ("/".join(("mul1", *combo, g)) for g in per_group)
        }

    output = Struct()
    grids = build_pdf_grid(pdfs, {name: tuple(axes[name]) for name in names})
    for path, grid in grids.items():
        output.add_field(path, grid)
    return output


def format_pdf_struct(
    histograms: Mapping[tuple[str, ...], Mapping[str, hist.Hist]],
    levels: Sequence[Mapping[str, str]],
    mul2_hist: hist.Hist | None = None,
) -> Struct:
    """Nest the histograms of the pdf tier by category and detector group.

    The histogram of a combination of categories and a group goes to
    ``mul1/<category>/.../<group>``, with a ``description`` attribute listing
    the categories. `mul2_hist` goes to ``mul2/all``.

    Parameters
    ----------
    histograms
        the histograms of :func:`new_histograms`, by combination of
        categories and group.
    levels
        the category levels, name to description, see
        :func:`.selections.category_levels`.
    mul2_hist
        the 2D histogram of the multiplicity-2 events.
    """
    descriptions = {k: v for level in levels for k, v in level.items()}
    output = Struct()
    for combo, per_group in histograms.items():
        desc = "multiplicity 1" + "".join(f", {descriptions[c]}" for c in combo)
        for g, h in per_group.items():
            output.add_field(
                "/".join(("mul1", *combo, g)),
                Histogram(h, attrs={"description": desc}),
            )
    if mul2_hist is not None:
        output.add_field(
            "mul2/all",
            Histogram(
                mul2_hist,
                attrs={
                    "description": "multiplicity-2 events: (E_low, E_high) for pairs of ON detectors"
                },
            ),
        )
    return output


def write_pdf_file(
    lh5_file: str | Path,
    pdf: Struct,
    *,
    nr_sim_events: int | None = None,
    livetime_in_s: float | None = None,
) -> None:
    """Write a pdf tier file: the ``pdf`` struct and its normalisation.

    Parameters
    ----------
    lh5_file
        the file to write.
    pdf
        the histograms, see :func:`format_pdf_struct`.
    nr_sim_events
        number of simulated primaries (simulations).
    livetime_in_s
        livetime in s (data).
    """
    lh5.write(pdf, "pdf", lh5_file, wo_mode="w")
    if nr_sim_events is not None:
        lh5.write(Scalar(nr_sim_events), "nr_sim_events", lh5_file, wo_mode="append")
    if livetime_in_s is not None:
        lh5.write(Scalar(livetime_in_s), "livetime_in_s", lh5_file, wo_mode="append")


def histogram_paths(lh5_file: str | Path) -> list[str]:
    """Return the paths of the histograms below ``pdf/`` in a pdf tier file."""
    paths = []
    with h5py.File(lh5_file, "r") as f:
        f["pdf"].visititems(
            lambda name, obj: paths.append(name)
            if isinstance(obj, h5py.Group) and "binning" in obj
            else None
        )
    return paths


def merge_pdf_files(files: Iterable[str | Path], output: str | Path) -> None:
    """Sum the histograms of several pdf tier files into one file.

    The histograms at the same path are added, so the files must hold the
    same paths and binning: the PDFs of one simulation over several
    productions, or the data histograms of several runs. The root scalars
    ``nr_sim_events`` and ``livetime_in_s`` are summed too, when present.

    Parameters
    ----------
    files
        the pdf tier files to sum.
    output
        the file to write.
    """
    files = [str(f) for f in files]
    pdf = Struct()
    for path in histogram_paths(files[0]):
        h = lh5.read(f"pdf/{path}", files[0])
        for f in files[1:]:
            h.weights.nda += lh5.read(f"pdf/{path}", f).weights.nda
        pdf.add_field(path, h)
    lh5.write(pdf, "pdf", output, wo_mode="w")

    for name in ("nr_sim_events", "livetime_in_s"):
        if name in lh5.ls(files[0]):
            total = sum(lh5.read(name, f).value for f in files)
            lh5.write(Scalar(total), name, output, wo_mode="append")


def read_pdf(
    selection: str | Iterable[str],
    lh5_file: str | Path,
    group: str = "all",
) -> hist.Hist:
    """Read the sum of the 1D histograms of the pdf tier below one or more paths.

    The categories of the pdf tier do not overlap, so any selection is a sum
    of categories. A path in `selection` selects every category below it,
    and ``*`` matches any category at its level.

    Parameters
    ----------
    selection
        path or paths below ``pdf/``, without the detector group.
    lh5_file
        output file of the pdf tier.
    group
        detector group.

    Examples
    --------
    >>> read_pdf("mul1", "pdf.lh5")  # all multiplicity-1 events
    >>> read_pdf("mul1/not_spms_coincident", "pdf.lh5")  # after the LAr veto
    >>> read_pdf("mul1/*/is_ss_aoe", "pdf.lh5")  # after the A/E cuts only
    >>> read_pdf(
    ...     ["mul1/*/is_ss_aoe", "mul1/*/is_low_aoe"],  # after the high-side A/E cut
    ...     "pdf.lh5",
    ...     group="icpc",
    ... )
    """
    patterns = [selection] if isinstance(selection, str) else list(selection)
    patterns = [pat.strip("/").split("/") for pat in patterns]

    selected = []
    for path in histogram_paths(lh5_file):
        *levels, g = path.split("/")
        if g == group and any(
            len(levels) >= len(pat)
            and all(fnmatch(level, p) for level, p in zip(levels, pat, strict=False))
            for pat in patterns
        ):
            selected.append(path)

    if not selected:
        msg = f"no histogram of group {group!r} matches {selection!r} in {lh5_file}"
        raise ValueError(msg)

    return functools.reduce(
        operator.add,
        (lh5.read_as(f"pdf/{path}", str(lh5_file), "hist") for path in selected),
    )
