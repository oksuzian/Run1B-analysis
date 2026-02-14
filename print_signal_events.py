#!/usr/bin/env python3
"""Print per-event info for DIO events in the signal region with KL fit.

Usage:
  python analysis/print_signal_events.py datasets_DIOtail80_90_KL_Run1B-001.txt
  python analysis/print_signal_events.py --nfiles 5 --emin 90 datasets_DIOtail90_inf_KL_Run1B-001.txt
"""

import os
import argparse
import tempfile
import numpy as np
import awkward as ak

from pyutils.pyprocess import Processor

parser = argparse.ArgumentParser(description="Print DIO events in signal region")
parser.add_argument("filelist", help="Text file with ntuple paths")
parser.add_argument("--nfiles", type=int, default=None, help="Limit files")
parser.add_argument("--emin", type=float, default=90.0,
                    help="Min trkcalohit.edep to print (default: 90 MeV)")
args = parser.parse_args()

BRANCHES = [
    "evtinfo",
    "trkcalohit.edep", "trkcalohit.doca", "trkcalohit.csize", "trkcalohit.ctime",
    "trkcalohitmc.nsim", "trkcalohitmc.etot", "trkcalohitmc.eprimary",
    "trk.chisq", "trk.ndof", "trk.nactive",
    "trksegpars_kl",
    "caloclusters.energyDep_",
]

processor = Processor(tree_path="EventNtuple/ntuple", use_remote=False, verbosity=1)

flist = args.filelist
if args.nfiles is not None:
    with open(flist) as f:
        lines = [l for l in f if l.strip() and not l.strip().startswith("#")]
    lines = lines[:args.nfiles]
    tmp = tempfile.NamedTemporaryFile(mode="w", suffix=".txt", delete=False)
    tmp.writelines(lines)
    tmp.close()
    flist = tmp.name
    print(f"Using {len(lines)} files")

data = processor.process_data(file_list_path=flist, branches=BRANCHES, max_workers=10)
if args.nfiles is not None:
    os.unlink(flist)

has_fit = ak.num(data["trksegpars_kl"]) > 0
print(f"Total events: {len(data)}, with KL fit: {int(ak.sum(has_fit))}")

# Work with fitted events
d = {k: data[k][has_fit] for k in data.fields}

edep = d["trkcalohit.edep"]
best = ak.argmax(edep, axis=1, keepdims=False)
best = ak.fill_none(best, 0)

def pick(arr):
    return ak.to_numpy(ak.flatten(arr[ak.local_index(arr) == best]))

edep_np = pick(edep)
good = edep_np > 0  # has valid track-calo match
n_matched = int(np.sum(good))
print(f"With track-calo match: {n_matched}")

# Extract all variables for matched events
doca_np = pick(d["trkcalohit.doca"])[good]
csize_np = pick(d["trkcalohit.csize"])[good]
ctime_np = pick(d["trkcalohit.ctime"])[good]
chisq_np = pick(d["trk.chisq"])[good]
ndof_np = pick(d["trk.ndof"])[good]
nactive_np = pick(d["trk.nactive"])[good]
edep_np = edep_np[good]

# D0 from trksegpars_kl
kl = d["trksegpars_kl"]
first_seg = ak.firsts(kl, axis=2)
d0_per_trk = ak.fill_none(first_seg.d0, -9999)
d0_np = pick(d0_per_trk)[good]

# Max calo cluster energy
calo = d["caloclusters.energyDep_"]
max_calo_np = ak.to_numpy(ak.fill_none(ak.max(calo, axis=1), -1))[good]

# MC truth: one entry per valid (edep>0) trkcalohit match
# Use firsts to get the first valid match per event
nsim_np = ak.to_numpy(ak.fill_none(ak.firsts(d["trkcalohitmc.nsim"]), -1))[good]
etot_np = ak.to_numpy(ak.fill_none(ak.firsts(d["trkcalohitmc.etot"]), -1))[good]
epri_np = ak.to_numpy(ak.fill_none(ak.firsts(d["trkcalohitmc.eprimary"]), -1))[good]

# Event IDs
evtinfo = d["evtinfo"]
run_np = ak.to_numpy(evtinfo.run)[good]
subrun_np = ak.to_numpy(evtinfo.subrun)[good]
evt_np = ak.to_numpy(evtinfo.event)[good]
chi2ndf = np.where(ndof_np > 0, chisq_np / ndof_np, -1)

# Filter to signal region
sig = edep_np > args.emin
n_sig = int(np.sum(sig))
print(f"With trkcalohit.edep > {args.emin} MeV: {n_sig}\n")

if n_sig == 0:
    print("No events found in signal region.")
else:
    header = (f"{'Run':>6s} {'Sub':>5s} {'Event':>8s} | "
              f"{'Edep':>6s} {'D0':>7s} {'DOCA':>6s} {'CSize':>5s} {'Nact':>4s} {'Chi2/N':>6s} | "
              f"{'Nsim':>4s} {'Epri':>6s} {'Ep/Ed':>5s} | "
              f"{'CTime':>7s}")
    print(header)
    print("-" * len(header))

    # Sort by edep descending
    order = np.argsort(-edep_np[sig])
    for i in order:
        idx = np.where(sig)[0][i]
        ratio = epri_np[idx] / edep_np[idx] if edep_np[idx] > 0 else -1
        print(f"{run_np[idx]:6d} {subrun_np[idx]:5d} {evt_np[idx]:8d} | "
              f"{edep_np[idx]:6.1f} {d0_np[idx]:7.1f} {doca_np[idx]:6.1f} {csize_np[idx]:5.0f} "
              f"{nactive_np[idx]:4.0f} {chi2ndf[idx]:6.2f} | "
              f"{nsim_np[idx]:4d} {epri_np[idx]:6.1f} {ratio:5.2f} | "
              f"{ctime_np[idx]:7.1f}")
