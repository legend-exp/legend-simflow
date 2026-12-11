# ruff: noqa: I002

# Copyright (C) 2026 Luigi Pertoldi <gipert@pm.me>,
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

import functools

import awkward as ak
import hist
import lh5
import matplotlib.pyplot as plt
from dbetto.utils import load_dict
from lh5 import LH5Iterator

from legendsimflow import nersc, plot
from legendsimflow.partitioning import (
    entries_by_run,
    primaries_by_run,
    primaries_per_run,
)

# maximum number of events to plot, shared among the runs in proportion to
# their number of simulated primaries (i.e. to their livetime)
MAX_EVENTS = 5_000_000

args = nersc.dvs_ro_snakemake(snakemake)  # noqa: F821

BUFFER_LEN = "100*MB"

cvt_file = args.input.cvt_file
output_pdf = args.output[0]
simid = args.wildcards.simid

# select the first events of each run, so that all runs are represented with
# their livetime weight
n_events = primaries_per_run(
    primaries_by_run(load_dict(args.input.simstat_part_file)), MAX_EVENTS
)
# LH5Iterator refuses an empty entry list: without events there is nothing to skip
entries = entries_by_run(cvt_file, n_events, buffer_len=BUFFER_LEN) or None
evt_iter = functools.partial(
    LH5Iterator, cvt_file, "evt", buffer_len=BUFFER_LEN, entry_list=entries
)

# detect what data is available in the cvt file. skip_opt/skip_hit at the evt
# tier omit the spms/geds tables (and the coincident.spms flag), so probe the
# groups before plotting and build only the applicable panels.
_cvt_file_str = str(cvt_file)
_evt_groups = {k.removeprefix("evt/") for k in lh5.ls(_cvt_file_str, "evt/")}
has_geds = "geds" in _evt_groups
has_spms = "spms" in _evt_groups
has_psd = has_geds and "single_temp" in {
    k.removeprefix("evt/geds/psd/") for k in lh5.ls(_cvt_file_str, "evt/geds/psd/")
}
has_spms_coinc = has_spms and "spms" in {
    k.removeprefix("evt/coincident/") for k in lh5.ls(_cvt_file_str, "evt/coincident/")
}
has_rc = has_spms and "evt/spms/rc_energy" in lh5.ls(_cvt_file_str, "evt/spms/")


def _gimme_ehist():
    return hist.new.Reg(500, 0, 5000, name="energy (keV)").Double()


def _fill_ehist(h, evt_chunk, mask):
    evt = evt_chunk.view_as("ak")

    energy = evt.geds.energy

    # apply mask at energy level (mask is jagged: per-hit)
    energy = energy[mask]

    # remove empty arrays
    energy = energy[ak.count(energy, axis=-1) > 0]

    # compute event total energy
    energy = ak.sum(energy, axis=-1)

    h.fill(energy)


def _plot_ehist(ax, mask, **kwargs):
    kwargs = {"fill": True} | kwargs

    h = _gimme_ehist()
    for evt_chunk in evt_iter():
        _fill_ehist(h, evt_chunk, mask(evt_chunk.view_as("ak")))

    plot.plot_hist(h, ax=ax, **kwargs)


def _panel_energy_basic(ax):
    _plot_ehist(
        ax,
        lambda evt: evt.coincident.geds,
        color="black",
        fill=False,
        linewidth=1,
        label="evt.coincident.geds",
    )
    base_mask = lambda evt: evt.coincident.geds & evt.geds.quality.is_good_channel  # noqa: E731
    _plot_ehist(
        ax,
        base_mask,
        color="tab:gray",
        fill=False,
        label="geds.quality.is_good_channel",
    )
    _plot_ehist(
        ax,
        lambda evt: base_mask(evt) & (evt.geds.multiplicity == 1),
        color="silver",
        label="... geds.multiplicity == 1",
    )
    # the ~coincident.spms cut is only available when the spms tier was built
    if has_spms_coinc:
        _plot_ehist(
            ax,
            lambda evt: (
                base_mask(evt) & (evt.geds.multiplicity == 1) & ~evt.coincident.spms
            ),
            color="tab:blue",
            label="... ~coincident.spms",
        )

    ax.set_yscale("log")
    ax.legend()


def _panel_energy_psd(ax):
    base_mask = (  # noqa: E731
        lambda evt: (
            evt.coincident.geds
            & (evt.geds.multiplicity == 1)
            & evt.geds.quality.is_good_channel
            & evt.geds.psd.single_temp.has_aoe
            & evt.geds.psd.is_good
        )
    )
    _plot_ehist(
        ax,
        base_mask,
        color="silver",
        label="geds.quality.is_good_channel & geds.psd.single_temp.has_aoe & geds.psd.is_good & geds.multiplicity == 1",
    )
    _plot_ehist(
        ax,
        lambda evt: base_mask(evt) & evt.geds.psd.single_temp.is_single_site,
        color="tab:green",
        label="... geds.psd.single_temp.is_single_site",
    )
    # the ~coincident.spms cut is only available when the spms tier was built
    if has_spms_coinc:
        _plot_ehist(
            ax,
            lambda evt: (
                base_mask(evt)
                & evt.geds.psd.single_temp.is_single_site
                & ~evt.coincident.spms
            ),
            color="tab:red",
            label="... ~coincident.spms",
        )

    ax.set_yscale("log")
    ax.legend()


def _panel_geds_multiplicity(ax):
    h = hist.new.IntCategory(range(10), name="geds multiplicity").Double()
    for evt_chunk in evt_iter(field_mask=["geds/multiplicity"]):
        h.fill(evt_chunk.view_as("ak").geds.multiplicity)
    plot.plot_hist(h, ax)


def _panel_spms_multiplicity(ax):
    h_spms_mult_sim = hist.new.IntCategory(range(60), name="spms multiplicity").Double()
    if has_rc:
        h_spms_mult_rc = hist.new.IntCategory(
            range(60), name="spms multiplicity"
        ).Double()
    field_mask = ["spms/multiplicity"]
    if has_rc:
        field_mask.append("spms/rc_energy")
    for evt_chunk in evt_iter(field_mask=field_mask):
        spms = evt_chunk.view_as("ak").spms
        h_spms_mult_sim.fill(spms.multiplicity)
        if has_rc:
            h_spms_mult_rc.fill(ak.sum(ak.any(spms.rc_energy > 0, axis=-1), axis=-1))
    plot.plot_hist(h_spms_mult_sim, ax, label="simulated")
    if has_rc:
        plot.plot_hist(h_spms_mult_rc, ax, label="random coincidences")
    ax.set_yscale("log")
    if has_rc:
        ax.legend()


def _panel_light_per_event(ax):
    h_npe_sim = hist.new.Reg(
        200, 0, 150, name="light per event (photoelectrons)"
    ).Double()
    if has_rc:
        h_npe_rc = hist.new.Reg(
            200, 0, 150, name="light per event (photoelectrons)"
        ).Double()
    field_mask = ["spms/energy_sum"]
    if has_rc:
        field_mask.append("spms/rc_energy")
    for evt_chunk in evt_iter(field_mask=field_mask):
        spms = evt_chunk.view_as("ak").spms
        h_npe_sim.fill(spms.energy_sum)
        if has_rc:
            h_npe_rc.fill(ak.sum(ak.sum(spms.rc_energy, axis=-1), axis=-1))
    plot.plot_hist(h_npe_sim, ax, flow="hint", label="simulated")
    if has_rc:
        plot.plot_hist(h_npe_rc, ax, flow="hint", label="random coincidences")
    ax.set_ylabel("counts")
    ax.set_yscale("log")
    ax.legend()


def _panel_pe_time(ax):
    h_time_sim = hist.new.Reg(
        375, -1000, 5000, name="photoelectron time relative to trigger (ns)"
    ).Double()
    if has_rc:
        h_time_rc = hist.new.Reg(
            375, -1000, 5000, name="photoelectron time relative to trigger (ns)"
        ).Double()
    # both spms/time and spms/rc_time are relative to the trigger
    field_mask = ["spms/time"]
    if has_rc:
        field_mask.append("spms/rc_time")
    for evt_chunk in evt_iter(field_mask=field_mask):
        evt = evt_chunk.view_as("ak")
        h_time_sim.fill(ak.flatten(evt.spms.time, axis=None))
        if has_rc:
            h_time_rc.fill(ak.flatten(evt.spms.rc_time, axis=None))
    plot.plot_hist(h_time_sim, ax, flow="none", label="simulated")
    if has_rc:
        plot.plot_hist(h_time_rc, ax, flow="none", label="random coincidences")
    ax.set_ylabel("counts / 16 ns")
    ax.set_yscale("log")
    ax.legend()


# assemble the figure from the panels available for this cvt file. wide (energy)
# panels get a full-width row each; small panels are laid out two per row. with
# both geds and spms present this reproduces the original 4-row layout.
wide_panels = []
small_panels = []
if has_geds:
    wide_panels.append(_panel_energy_basic)
if has_psd:
    wide_panels.append(_panel_energy_psd)
if has_geds:
    small_panels.append(_panel_geds_multiplicity)
if has_spms:
    small_panels.extend(
        [_panel_spms_multiplicity, _panel_light_per_event, _panel_pe_time]
    )

n_small_rows = (len(small_panels) + 1) // 2
n_rows = len(wide_panels) + n_small_rows

fig = plt.figure(figsize=(14, 4 * n_rows))
outer = fig.add_gridspec(nrows=n_rows, ncols=1)

row = 0
for panel in wide_panels:
    panel(fig.add_subplot(outer[row]))
    row += 1

for i in range(0, len(small_panels), 2):
    chunk = small_panels[i : i + 2]
    gs = outer[row].subgridspec(1, len(chunk))
    for j, panel in enumerate(chunk):
        panel(fig.add_subplot(gs[0, j]))
    row += 1

fig.suptitle(f"{simid}: evt tier (at most {MAX_EVENTS:.0e} events)")

plot.decorate(fig)
fig.savefig(output_pdf)
