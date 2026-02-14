#!/usr/bin/env python3
"""Compare CE signal vs DIO 80-90 track-calo variables using pyutils.

Produces two pages:
  1. Using caloclusters.energyDep_ (max cluster per event)
  2. Using trkcalohit.edep (cluster matched to track via KL fit)

Usage:
  python analysis/plot_ce_vs_dio_compare.py --nfiles 5
"""

import os
import argparse
import tempfile
import numpy as np
import awkward as ak
import matplotlib.pyplot as plt

from pyutils.pyprocess import Processor
from pyutils.pyplot import Plot

_script_dir = os.path.dirname(os.path.abspath(__file__))
plot_dir = os.path.join(_script_dir, "plots")
os.makedirs(plot_dir, exist_ok=True)

parser = argparse.ArgumentParser(description="CE vs DIO 80-90 comparison plots")
parser.add_argument("--nfiles", type=int, default=None, help="Limit files per dataset")
parser.add_argument("--logy", action="store_true")
args = parser.parse_args()

CE_LIST = os.path.join(os.path.dirname(_script_dir), "datasets_CeEndpointMixLow_KL_Run1B-001.txt")
DIO_LIST = os.path.join(os.path.dirname(_script_dir), "datasets_DIOtail80_90_KL_Run1B-001.txt")

BRANCHES = [
    "caloclusters.energyDep_",
    "trkcalohit.edep", "trkcalohit.doca", "trkcalohit.csize", "trkcalohit.ctime",
    "trk.chisq", "trk.ndof", "trk.nactive", "trk.fitcon",
    "trksegpars_kl",
]

processor = Processor(tree_path="EventNtuple/ntuple", use_remote=False, verbosity=2)


def load_data(flist, nfiles=None):
    actual_flist = flist
    if nfiles is not None:
        with open(flist) as f:
            lines = [l for l in f if l.strip() and not l.strip().startswith("#")]
        lines = lines[:nfiles]
        tmp = tempfile.NamedTemporaryFile(mode="w", suffix=".txt", delete=False)
        tmp.writelines(lines)
        tmp.close()
        actual_flist = tmp.name
        print(f"  Using {len(lines)} files")

    data = processor.process_data(
        file_list_path=actual_flist, branches=BRANCHES, max_workers=5,
    )
    if nfiles is not None:
        os.unlink(actual_flist)

    has_fit = ak.num(data["trksegpars_kl"]) > 0
    n_with_fit = int(ak.sum(has_fit))
    print(f"  Total events: {len(data)}, with KL fit: {n_with_fit}")

    # --- Calo cluster (global max per event) ---
    calo_edep = data["caloclusters.energyDep_"][has_fit]
    max_calo = ak.to_numpy(ak.fill_none(ak.max(calo_edep, axis=1), -1))

    # --- Track-matched quantities (best track = max trkcalohit.edep) ---
    edep = data["trkcalohit.edep"][has_fit]
    doca = data["trkcalohit.doca"][has_fit]
    csize = data["trkcalohit.csize"][has_fit]
    ctime = data["trkcalohit.ctime"][has_fit]
    chisq = data["trk.chisq"][has_fit]
    ndof = data["trk.ndof"][has_fit]
    nactive = data["trk.nactive"][has_fit]
    fitcon = data["trk.fitcon"][has_fit]

    # D0 from trksegpars_kl — first segment per track
    kl = data["trksegpars_kl"][has_fit]
    d0_per_trk = ak.firsts(kl, axis=2).d0
    d0_per_trk = ak.fill_none(d0_per_trk, -9999)

    # Pick track with max trkcalohit.edep
    best = ak.argmax(edep, axis=1, keepdims=False)
    best = ak.fill_none(best, 0)

    def pick(arr):
        return ak.to_numpy(ak.flatten(arr[ak.local_index(arr) == best]))

    edep_np = pick(edep)
    doca_np = pick(doca)
    csize_np = pick(csize)
    ctime_np = pick(ctime)
    chisq_np = pick(chisq)
    ndof_np = pick(ndof)
    nactive_np = pick(nactive)
    fitcon_np = pick(fitcon)
    d0_np = pick(d0_per_trk)

    # Filter to events with a valid track-calo match
    good = edep_np > 0
    chi2ndf = np.where(ndof_np > 0, chisq_np / ndof_np, -1)

    return {
        "max_calo": max_calo[max_calo > 0],
        "edep": edep_np[good],
        "doca": doca_np[good],
        "csize": csize_np[good],
        "ctime": ctime_np[good],
        "chi2ndf": chi2ndf[good],
        "nactive": nactive_np[good],
        "fitcon": fitcon_np[good],
        "d0": d0_np[good],
    }


print("=== Loading CE ===")
ce = load_data(CE_LIST, args.nfiles)
print(f"  Calo clusters: {len(ce['max_calo'])}, calo-matched tracks: {len(ce['edep'])}")

print("\n=== Loading DIO 80-90 ===")
dio = load_data(DIO_LIST, args.nfiles)
print(f"  Calo clusters: {len(dio['max_calo'])}, calo-matched tracks: {len(dio['edep'])}")

plotter = Plot()

# === Page 1: Max calo cluster energy (no track matching) ===
fig1, ax1 = plt.subplots(figsize=(8, 6))
plotter.plot_1D_overlay(
    {"CE": ce["max_calo"], "DIO 80-90": dio["max_calo"]},
    nbins=50, xmin=60, xmax=110,
    xlabel="Max Calo Cluster E [MeV]", ylabel="Normalized",
    title="Max Calo Cluster Energy (all clusters, KL fit required)",
    norm_by_area=True, log_y=args.logy,
    leg=False, ax=ax1, show=False,
)
ax1.legend(fontsize=10, loc="upper right")
out1 = os.path.join(plot_dir, "ce_vs_dio80_calocluster.png")
fig1.savefig(out1, dpi=150, bbox_inches="tight")
plt.close(fig1)
print(f"\nSaved: {out1}")

# === Page 2: Track-matched calo hit (trkcalohit.edep) + track variables ===
# Filter DIO to events with trkcalohit.edep > 90 MeV
mask = dio["edep"] > 90
dio_hi = {k: v[mask] for k, v in dio.items() if k != "max_calo"}
print(f"  DIO with trkcalohit.edep > 90 MeV: {len(dio_hi['edep'])}")

variables = [
    ("edep",    "TrkCaloHit E [MeV]",      50, 60, 110),
    ("d0",      "Track D0 [mm]",           50, -600, 600),
    ("doca",    "TrkCaloHit DOCA [mm]",    50, -100, 100),
    ("csize",   "Cluster Size [crystals]", 20, 0, 20),
    ("chi2ndf", "Track Chi2/NDF",          50, 0, 10),
    ("nactive", "Track N Active Hits",     50, 0, 100),
    ("ctime",   "TrkCaloHit Time [ns]",    50, 400, 1700),
]

fig2, axes = plt.subplots(2, 4, figsize=(18, 9))
axes = axes.flatten()

for i, (var, xlabel, nbins, xmin, xmax) in enumerate(variables):
    ax = axes[i]
    hists = {"CE": ce[var], "DIO 80-90 (E>90)": dio_hi[var]}
    plotter.plot_1D_overlay(
        hists,
        nbins=nbins, xmin=xmin, xmax=xmax,
        xlabel=xlabel, ylabel="Normalized",
        norm_by_area=True, log_y=args.logy,
        leg=False, ax=ax, show=False,
    )
    ax.legend(fontsize=8, loc="upper right")

# Hide unused subplot
for j in range(len(variables), len(axes)):
    axes[j].set_visible(False)

fig2.suptitle("CE vs DIO 80-90 (trkcalohit E>90 MeV): Track-Calo Variables", fontsize=13)
fig2.tight_layout()
out2 = os.path.join(plot_dir, "ce_vs_dio80_trkcalohit.png")
fig2.savefig(out2, dpi=150, bbox_inches="tight")
plt.close(fig2)
print(f"Saved: {out2}")
