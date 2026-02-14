#!/usr/bin/env python3
"""Calo edep overlay plot with normalization using pyutils.

Gencount for weights comes from analysis/gencount.py (genFilterEff). Pass SAM
dataset names; nts.*.root is allowed (resolved to parent mcs in gencount.py).

Usage:
  # Single DIO (--dio-dataset: mcs.*.art or nts.*.root):
  python analysis/plot_calo_edep_pyutils.py --mode Low --weeks 1 --logy \\
    --dio-dataset nts.mu2e.DIOtail90_infMixLowTriggerable-KL.Run1B-001.root \\
    datasets_DIOtail90_inf_KL_Run1B-001.txt

  # DIO + CE overlay:
  python analysis/plot_calo_edep_pyutils.py --mode Low --weeks 1 --logy \\
    --ce datasets_CeEndpointMixLow_KL_Run1B-001.txt \\
    --ce-dataset nts.mu2e.CeEndpointMixLowTriggerable-KL.Run1B-001.root --rue 1e-9 \\
    --dio-dataset nts.mu2e.DIOtail90_infMixLowTriggerable-KL.Run1B-001.root \\
    datasets_DIOtail90_inf_KL_Run1B-001.txt

  # Multiple DIO tails: --dio emin:filelist:dataset (dataset can be nts.*.root)
  python analysis/plot_calo_edep_pyutils.py --mode Low --weeks 1 --logy \\
    --dio 80:datasets_DIOtail80_90_KL_Run1B-001.txt:nts.mu2e.DIOtail80_90MixLowTriggerable-KL.Run1B-001.root \\
    --ce ... --ce-dataset ... datasets_DIOtail90_inf_KL_Run1B-001.txt
"""

import os
import argparse
import numpy as np
import awkward as ak
from scipy import stats as sp_stats

from pyutils.pyprocess import Processor
from pyutils.pyplot import Plot
from normalization import Norm

_script_dir = os.path.dirname(os.path.abspath(__file__))
plot_dir = os.path.join(_script_dir, "plots")
os.makedirs(plot_dir, exist_ok=True)

# --- Parse arguments ---
parser = argparse.ArgumentParser(description="Calo edep plot with normalization")
parser.add_argument("filelist", nargs="?", default=None,
                    help="Primary DIO file list (emin=90)")
parser.add_argument("--mode", default=None, choices=["Low", "1BB", "2BB"],
                    help="Beam mode for normalization")
parser.add_argument("--weeks", type=float, default=1, help="Weeks of running")
parser.add_argument("--logy", action="store_true")
parser.add_argument("--ce", default=None, help="CE signal file list to overlay")
parser.add_argument("--ce-dataset", default=None,
                    help="SAM dataset for CE gencount (mcs.*.art or nts.*.root)")
parser.add_argument("--rue", type=float, default=1e-9, help="R_mue for CE normalization")
parser.add_argument("--dio-dataset", default=None,
                    help="SAM dataset for primary DIO gencount (mcs.*.art or nts.*.root)")
parser.add_argument("--dio", action="append", metavar="EMIN:FILELIST[:DATASET]",
                    help="Additional DIO tail: emin:filelist or emin:filelist:dataset")
parser.add_argument("--nfiles", type=int, default=None,
                    help="Limit number of files per dataset")
parser.add_argument("--combine", action="store_true",
                    help="Sum all DIO tails into one curve and plot with error bars")
parser.add_argument("--sensitivity", nargs=2, type=float, metavar=("E_LO", "E_HI"),
                    help="Compute sensitivity in signal window [E_LO, E_HI] MeV (requires --ce and --combine)")
args = parser.parse_args()

file_list = args.filelist or os.path.join(
    os.path.dirname(_script_dir),
    "datasets_DIOtail90_inf_KL_Run1B-001.txt",
)
base_name = os.path.splitext(os.path.basename(file_list))[0]


def load_max_edep(flist, processor, nfiles=None):
    """Load data, filter on KL fit, return (max_calo, max_trkcalo, n_with_fit).

    max_calo:    max caloclusters.energyDep_ per event (all clusters)
    max_trkcalo: max trkcalohit.edep per event (track-matched cluster)
    """
    import tempfile
    actual_flist = flist
    if nfiles is not None:
        with open(flist) as f:
            lines = [l for l in f if l.strip() and not l.strip().startswith("#")]
        lines = lines[:nfiles]
        tmp = tempfile.NamedTemporaryFile(mode="w", suffix=".txt", delete=False)
        tmp.writelines(lines)
        tmp.close()
        actual_flist = tmp.name
        print(f"  Using {len(lines)} of {sum(1 for _ in open(flist) if _.strip())} files")

    data = processor.process_data(
        file_list_path=actual_flist,
        branches=["caloclusters.energyDep_", "trkcalohit.edep", "trksegpars_kl"],
        max_workers=10,
    )
    if nfiles is not None:
        os.unlink(actual_flist)

    has_line_fit = ak.num(data["trksegpars_kl"]) > 0
    n_with_fit = int(ak.sum(has_line_fit))
    n_total = len(data)
    print(f"Total events: {n_total}, with KL fit: {n_with_fit}")

    # Max calo cluster energy (all clusters)
    calo = data["caloclusters.energyDep_"][has_line_fit]
    max_calo = ak.to_numpy(ak.fill_none(ak.max(calo, axis=1), -1))
    max_calo = max_calo[~np.isnan(max_calo) & (max_calo > 0)]

    # Max track-matched calo hit energy
    trkcalo = data["trkcalohit.edep"][has_line_fit]
    max_trkcalo = ak.to_numpy(ak.fill_none(ak.max(trkcalo, axis=1), -1))
    max_trkcalo = max_trkcalo[max_trkcalo > 0]

    print(f"  Events with calo cluster: {len(max_calo)}, with trk-calo match: {len(max_trkcalo)}")
    return max_calo, max_trkcalo, n_with_fit


processor = Processor(
    tree_path="EventNtuple/ntuple", use_remote=False, verbosity=2
)

# --- Plot settings ---
bin_width = 1.0
x_lo, x_hi = 40.0, 120.0
n_bins = int((x_hi - x_lo) / bin_width)

if args.mode and (args.ce or args.dio):
    # --- Overlay mode ---
    import matplotlib.pyplot as plt
    norm = Norm(run=1440, mode=args.mode, weeks=args.weeks)
    hists_calo = {}      # caloclusters.energyDep_
    hists_trkcalo = {}   # trkcalohit.edep
    weights_calo = []
    weights_trkcalo = []

    # Primary DIO (emin=90) — only if filelist provided
    if args.filelist:
        print("=== Loading DIO >90 MeV ===")
        calo_90, trkcalo_90, nfit_90 = load_max_edep(file_list, processor, args.nfiles)
        if not args.dio_dataset:
            raise SystemExit("--dio-dataset required for normalization when using --mode")
        w_90 = norm.dio_weight_from_gencount(emin=90, dataset=args.dio_dataset)
        print(f"  DIO yield(>90) = {norm.dio_yield(emin=90):.2f}, weight = {w_90:.6e}")
        print(f"  Reconstructed events: {nfit_90}")
        hists_calo["DIO >90 MeV"] = calo_90
        hists_trkcalo["DIO >90 MeV"] = trkcalo_90
        weights_calo.append(np.full(len(calo_90), w_90))
        weights_trkcalo.append(np.full(len(trkcalo_90), w_90))

    # Additional DIO tails (format: emin:filelist or emin:filelist:dataset)
    if args.dio:
        for spec in args.dio:
            parts = spec.split(":", 2)
            emin_str, fpath = parts[0], parts[1]
            dio_ds = parts[2] if len(parts) > 2 else None
            emin = int(emin_str)
            print(f"\n=== Loading DIO >{emin} MeV ===")
            calo, trkcalo, nfit = load_max_edep(fpath, processor, args.nfiles)
            if not dio_ds:
                raise SystemExit(f"--dio {spec}: dataset required for weight (use emin:filelist:dataset)")
            w = norm.dio_weight_from_gencount(emin=emin, dataset=dio_ds)
            print(f"  DIO yield(>{emin}) = {norm.dio_yield(emin=emin):.2f}, weight = {w:.6e}")
            print(f"  Reconstructed events: {nfit}")
            hists_calo[f"DIO >{emin} MeV"] = calo
            hists_trkcalo[f"DIO >{emin} MeV"] = trkcalo
            weights_calo.append(np.full(len(calo), w))
            weights_trkcalo.append(np.full(len(trkcalo), w))

    # CE signal
    if args.ce:
        print("\n=== Loading CE ===")
        ce_calo, ce_trkcalo, ce_nfit = load_max_edep(args.ce, processor, args.nfiles)
        if not args.ce_dataset:
            raise SystemExit("--ce-dataset required for CE normalization when using --ce and --mode")
        ce_w = norm.ce_weight_from_gencount(rue=args.rue, dataset=args.ce_dataset)
        print(f"  CE yield(Rmue={args.rue:.0e}) = {norm.ce_yield(rue=args.rue):.2f}, weight = {ce_w:.6e}")
        print(f"  Reconstructed events: {ce_nfit}")
        lbl = f"CE (Rmue={args.rue:.0e})"
        hists_calo[lbl] = ce_calo
        hists_trkcalo[lbl] = ce_trkcalo
        weights_calo.append(np.full(len(ce_calo), ce_w))
        weights_trkcalo.append(np.full(len(ce_trkcalo), ce_w))

    plotter = Plot()

    def make_overlay(hists, weights, title, out_path):
        fig, ax = plt.subplots()
        plotter.plot_1D_overlay(
            hists, weights=weights,
            nbins=n_bins, xmin=x_lo, xmax=x_hi,
            title=title, xlabel="E [MeV]",
            ylabel=f"Events / {bin_width} MeV",
            log_y=args.logy, leg=False, ax=ax, show=False,
        )
        ax.legend(fontsize=8, loc="upper right")
        fig.savefig(out_path, dpi=150, bbox_inches="tight")
        plt.close(fig)
        print(f"Saved: {out_path}")

    def make_combined(dio_hists, dio_weights, ce_data, ce_weight, title, out_path):
        """Sum all DIO tails into one histogram with error bars, overlay CE."""
        bins = np.linspace(x_lo, x_hi, n_bins + 1)
        bin_centers = 0.5 * (bins[:-1] + bins[1:])

        # Accumulate DIO: sum weighted counts and sum of w^2 per bin
        dio_counts = np.zeros(n_bins)
        dio_err2 = np.zeros(n_bins)
        for label in dio_hists:
            arr = dio_hists[label]
            w_val = dio_weights[label]
            counts, _ = np.histogram(arr, bins=bins)
            dio_counts += counts * w_val
            dio_err2 += counts * w_val**2
        dio_err = np.sqrt(dio_err2)

        fig, ax = plt.subplots()
        # Plot combined DIO as step histogram with error bars
        ax.step(bins[:-1], dio_counts, where="post", color="steelblue",
                label="Combined DIO", linewidth=1.5)
        ax.errorbar(bin_centers, dio_counts, yerr=dio_err, fmt="none",
                    ecolor="steelblue", capsize=2, linewidth=1)

        # Overlay CE if present
        if ce_data is not None:
            ce_counts, _ = np.histogram(ce_data, bins=bins)
            ce_weighted = ce_counts * ce_weight
            ce_err = np.sqrt(ce_counts) * ce_weight
            ax.step(bins[:-1], ce_weighted, where="post", color="red",
                    label=f"CE (Rmue={args.rue:.0e})", linewidth=1.5)
            ax.errorbar(bin_centers, ce_weighted, yerr=ce_err, fmt="none",
                        ecolor="red", capsize=2, linewidth=1)

        ax.set_xlabel("E [MeV]")
        ax.set_ylabel(f"Events / {bin_width} MeV")
        ax.set_title(title)
        ax.set_xlim(x_lo, x_hi)
        if args.logy:
            ax.set_yscale("log")
        ax.legend(fontsize=8, loc="upper right")
        fig.savefig(out_path, dpi=150, bbox_inches="tight")
        plt.close(fig)
        print(f"Saved: {out_path}")

    if args.combine:
        # Build DIO-only dicts with per-dataset weight values (scalars)
        dio_calo = {}
        dio_trkcalo = {}
        dio_w_calo = {}
        dio_w_trkcalo = {}
        ce_calo_arr = ce_trkcalo_arr = ce_w_val = None

        for label in hists_calo:
            if label.startswith("DIO"):
                dio_calo[label] = hists_calo[label]
                dio_trkcalo[label] = hists_trkcalo[label]
            elif label.startswith("CE"):
                ce_calo_arr = hists_calo[label]
                ce_trkcalo_arr = hists_trkcalo[label]

        # Extract per-dataset weight (constant per event)
        for label in dio_calo:
            idx = list(hists_calo.keys()).index(label)
            dio_w_calo[label] = weights_calo[idx][0]
            dio_w_trkcalo[label] = weights_trkcalo[idx][0]

        if ce_calo_arr is not None:
            ce_idx = list(hists_calo.keys()).index(f"CE (Rmue={args.rue:.0e})")
            ce_w_val = weights_calo[ce_idx][0]

        make_combined(dio_calo, dio_w_calo, ce_calo_arr, ce_w_val,
                      f"Max Calo Cluster Energy ({args.mode}, {args.weeks:.0f} wk)",
                      os.path.join(plot_dir, f"{base_name}_combined_calocluster.png"))

        make_combined(dio_trkcalo, dio_w_trkcalo, ce_trkcalo_arr, ce_w_val,
                      f"TrkCaloHit Energy ({args.mode}, {args.weeks:.0f} wk)",
                      os.path.join(plot_dir, f"{base_name}_combined_trkcalohit.png"))

        # --- Sensitivity estimate ---
        if args.sensitivity and ce_trkcalo_arr is not None:
            sw_lo, sw_hi = args.sensitivity
            bins = np.linspace(x_lo, x_hi, n_bins + 1)

            def count_in_window(data, weight, lo, hi):
                """Count weighted events in [lo, hi)."""
                mask = (data >= lo) & (data < hi)
                n_raw = int(np.sum(mask))
                n_weighted = n_raw * weight
                err = np.sqrt(n_raw) * weight
                return n_raw, n_weighted, err

            print(f"\n{'='*60}")
            print(f"  Sensitivity Estimate: TrkCaloHit Energy")
            print(f"  Signal window: [{sw_lo:.0f}, {sw_hi:.0f}] MeV")
            print(f"  Mode: {args.mode}, {args.weeks:.0f} week(s), Rmue = {args.rue:.0e}")
            print(f"{'='*60}")

            # DIO background in window
            total_dio = 0.0
            total_dio_err2 = 0.0
            for label in dio_trkcalo:
                arr = dio_trkcalo[label]
                w = dio_w_trkcalo[label]
                n_raw, n_w, err = count_in_window(arr, w, sw_lo, sw_hi)
                total_dio += n_w
                total_dio_err2 += err**2
                print(f"  {label:20s}: {n_raw:8d} raw, {n_w:12.4f} weighted")
            total_dio_err = np.sqrt(total_dio_err2)
            print(f"  {'Combined DIO':20s}: {total_dio:12.4f} +/- {total_dio_err:.4f}")

            # CE signal in window
            ce_raw, ce_weighted, ce_err = count_in_window(
                ce_trkcalo_arr, ce_w_val, sw_lo, sw_hi)
            print(f"  {'CE signal':20s}: {ce_raw:8d} raw, {ce_weighted:12.4f} weighted")

            # SES = Rmue / N_CE
            if ce_weighted > 0:
                ses = args.rue / ce_weighted
                print(f"\n  Single Event Sensitivity (SES) = {ses:.3e}")
                print(f"    (Rmue at which 1 CE event expected in window)")

                # 90% CL upper limit (Poisson, 0 observed)
                # Feldman-Cousins for n_obs=0, b=total_dio:
                # For b~0: upper limit = 2.3 events -> Rmue_90 = 2.3 * SES
                # For b>0: use scipy
                from scipy.stats import poisson
                n_obs = 0  # expected observation = background only
                mu_90_no_bg = 2.3  # 90% CL for Poisson, 0 bg, 0 observed
                rmue_90_no_bg = mu_90_no_bg * ses

                print(f"\n  Expected 90% CL upper limits (0 events observed):")
                print(f"    No background:   Rmue < {rmue_90_no_bg:.3e}")

                if total_dio > 0:
                    # With background: solve for mu such that
                    # sum_{n=0}^{0} P(n|mu+b) = 0.10
                    # -> P(0|mu+b) = 0.10 -> mu+b = -ln(0.10) = 2.303
                    mu_90_with_bg = max(0, -np.log(0.10) - total_dio)
                    rmue_90_with_bg = mu_90_with_bg * ses
                    print(f"    With background: Rmue < {rmue_90_with_bg:.3e}  (b = {total_dio:.2f})")

                # Also report for different windows
                print(f"\n  --- Window scan (TrkCaloHit) ---")
                print(f"  {'Window':15s} {'N_DIO':>10s} {'N_CE':>10s} {'SES':>12s} {'90%CL(no bg)':>14s}")
                for lo, hi in [(90, 105), (93, 105), (95, 105), (95, 110), (97, 107)]:
                    d_tot = 0.0
                    for label in dio_trkcalo:
                        mask = (dio_trkcalo[label] >= lo) & (dio_trkcalo[label] < hi)
                        d_tot += int(np.sum(mask)) * dio_w_trkcalo[label]
                    ce_mask = (ce_trkcalo_arr >= lo) & (ce_trkcalo_arr < hi)
                    ce_n = int(np.sum(ce_mask)) * ce_w_val
                    if ce_n > 0:
                        s = args.rue / ce_n
                        r90 = 2.3 * s
                        print(f"  [{lo:3.0f}, {hi:3.0f}) MeV  {d_tot:10.4f} {ce_n:10.4f} {s:12.3e} {r90:14.3e}")
                    else:
                        print(f"  [{lo:3.0f}, {hi:3.0f}) MeV  {d_tot:10.4f} {ce_n:10.4f} {'N/A':>12s} {'N/A':>14s}")
            print()

    else:
        make_overlay(hists_calo, weights_calo,
                     f"Max Calo Cluster Energy ({args.mode}, {args.weeks:.0f} wk)",
                     os.path.join(plot_dir, f"{base_name}_overlay_calocluster.png"))

        make_overlay(hists_trkcalo, weights_trkcalo,
                     f"TrkCaloHit Energy ({args.mode}, {args.weeks:.0f} wk)",
                     os.path.join(plot_dir, f"{base_name}_overlay_trkcalohit.png"))

else:
    # --- Single histogram mode ---
    print("=== Loading DIO ===")
    max_calo, max_trkcalo, n_with_fit = load_max_edep(file_list, processor, args.nfiles)

    weight_val = None
    if args.mode:
        if not args.dio_dataset:
            raise SystemExit("--dio-dataset required for normalization when using --mode")
        norm = Norm(run=1440, mode=args.mode, weeks=args.weeks)
        weight_val = norm.dio_weight_from_gencount(emin=90, dataset=args.dio_dataset)
        print(f"Normalization: {args.mode}, {args.weeks} week(s), emin=90 MeV")
        print(f"  DIO yield = {norm.dio_yield(emin=90):.2f}, weight = {weight_val:.6e}")
        print(f"  Reconstructed events: {n_with_fit}")

    plotter = Plot()
    ylabel = f"Events / {bin_width} MeV" if weight_val is not None else f"Entries / {bin_width} MeV"

    for data_arr, label, suffix in [
        (max_calo, "Max Calo Cluster Energy", "calocluster"),
        (max_trkcalo, "TrkCaloHit Energy", "trkcalohit"),
    ]:
        weight = np.full(len(data_arr), weight_val) if weight_val is not None else None
        out_path = os.path.join(plot_dir, f"{base_name}_{suffix}.png")
        plotter.plot_1D(
            data_arr, nbins=n_bins, xmin=x_lo, xmax=x_hi,
            weights=weight, title=f"{label} per Event",
            xlabel="E [MeV]", ylabel=ylabel, col="steelblue",
            log_y=args.logy, stat_box=True, under_over=True,
            error_bars=True, out_path=out_path, dpi=150, show=False,
        )
        print(f"Saved: {out_path}")
