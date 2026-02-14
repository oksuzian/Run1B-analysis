#!/usr/bin/env python3
"""Plot max calo cluster energy per event from EventNtuple; count E >= 85 MeV.
   Only includes events that have a line fit (KL fit).
   Usage: python plot_calo_edep_nts.py [file1.root file2.root ...]
   Or:    python plot_calo_edep_nts.py filelist.txt  (one path per line)
   With no args, uses default: nts.owner.description.version.sequencer.root
   
   Output: <basename>_calo_edep.png in analysis/plots/
"""

import sys
import os
import numpy as np
import matplotlib.pyplot as plt
import uproot
import awkward as ak
from scipy.optimize import curve_fit
from scipy import stats

# Plots go to analysis/plots/ (next to this script)
_script_dir = os.path.dirname(os.path.abspath(__file__))
plot_dir = os.path.join(_script_dir, 'plots')
os.makedirs(plot_dir, exist_ok=True)


def resolve_path(input_file):
    """Resolve a file path, checking relative to parent (Run1B) dir if needed."""
    if input_file.startswith("root://") or input_file.startswith("/pnfs/"):
        return input_file
    if os.path.isfile(input_file):
        return input_file
    parent_path = os.path.join(os.path.dirname(_script_dir), input_file)
    if os.path.isfile(parent_path):
        return parent_path
    return None


def read_file(input_file):
    """Read one ROOT file and return (max_edep array, n_events, n_with_fit).
       Returns None on failure.
    """
    resolved = resolve_path(input_file)
    if resolved is None:
        print(f"File not found: {input_file}")
        return None

    f = uproot.open(resolved)
    tree = f["EventNtuple/ntuple"]
    n_events = tree.num_entries

    e_dep_ak = tree["caloclusters.energyDep_"].array(library="ak")
    try:
        segpars_kl = tree["trksegpars_kl"].array(library="ak")
        has_line_fit = ak.num(segpars_kl) > 0
        n_with_fit = int(ak.sum(has_line_fit))
        print(f"[{os.path.basename(input_file)}] Events: {n_events} (with line fit: {n_with_fit})")
        e_dep_ak = e_dep_ak[has_line_fit]
    except KeyError:
        print(f"[{os.path.basename(input_file)}] Warning: trksegpars_kl not found, using all events")
        print(f"[{os.path.basename(input_file)}] Events: {n_events}")
        n_with_fit = n_events

    max_edep_ak = ak.max(e_dep_ak, axis=1)
    max_edep = ak.to_numpy(max_edep_ak)
    return max_edep, n_events, n_with_fit


def make_plot(max_edep, n_with_fit, output_name, do_fit=True, weight=1.0, logy=False):
    """Create and save the calo edep plot from combined data."""
    bin_width = 0.5
    x_lo, x_hi = 20.0, 110.0
    n_bins = int((x_hi - x_lo) / bin_width)
    bins_edep = np.linspace(x_lo, x_hi, n_bins + 1)
    in_range = (max_edep >= x_lo) & (max_edep <= x_hi)
    edep_plot = max_edep[in_range]
    n_above_85 = np.sum(max_edep >= 85.0)
    eff_pct = 100.0 * n_above_85 / 1_000_000.0
    print(f"Events with max cluster E >= 85 MeV: {n_above_85} / {n_with_fit} ({100*n_above_85/n_with_fit:.2f}%)")
    if weight != 1.0:
        print(f"Weight: {weight:.6e}")
        print(f"Weighted events >= 85 MeV: {n_above_85 * weight:.2f}")
    else:
        print(f"{n_above_85}/1e6 = {eff_pct:.4f}%")

    fig, ax = plt.subplots(figsize=(8, 6))
    weights_arr = np.full(len(edep_plot), weight) if weight != 1.0 else None
    counts, _, _ = ax.hist(edep_plot, bins=bins_edep, weights=weights_arr, histtype="step", linewidth=1.5, color="steelblue")
    bin_centers = (bins_edep[:-1] + bins_edep[1:]) / 2
    entries = int(np.sum((max_edep >= x_lo) & (max_edep <= x_hi)))
    underflow = np.sum(max_edep < x_lo)
    overflow = np.sum(max_edep > x_hi)
    mean_edep = np.mean(edep_plot) if len(edep_plot) else 0
    std_edep = np.std(edep_plot) if len(edep_plot) > 1 else 0
    skew_edep = stats.skew(edep_plot) if len(edep_plot) > 2 else 0
    if logy:
        ax.set_yscale("log")

    # Asymmetric LogNormal fit (Eq 6.3, 6.4)
    chi2_ndf = prob = eta_fit = sigma_fit = mu_fit = N_fit = s0_fit = None

    if do_fit:
        fit_lo, fit_hi = 65.0, 100.0
        mask = (bin_centers >= fit_lo) & (bin_centers <= fit_hi)
        x_fit = bin_centers[mask]
        y_fit = counts[mask].astype(float)

        XI = 2.35

        def asym_log_normal(x, N, mu, sigma, eta):
            arg = 1.0 - eta * (x - mu) / sigma
            valid = arg > 0
            out = np.zeros_like(x, dtype=float)
            if not np.any(valid):
                return out
            s0 = (2.0 / XI) * np.arcsinh(eta * XI / 2.0)
            if s0 <= 0:
                return out
            ln_arg = np.where(valid, np.log(arg), 0)
            density = np.where(valid, np.exp(-(ln_arg ** 2) / (2 * s0 ** 2)) * (eta / (np.sqrt(2 * np.pi) * sigma * s0)), 0)
            out = np.where(valid, N * density * bin_width, 0)
            return out

        if np.sum(y_fit) > 0:
            n_guess = float(np.sum(y_fit))
            p0 = (n_guess, 93.0, 4.5, 0.4)
            bounds = ([0, 80, 0.5, 0.01], [np.inf, 100, 15, 2.0])
            try:
                popt, pcov = curve_fit(asym_log_normal, x_fit, y_fit, p0=p0, bounds=bounds, maxfev=10000)
                N_fit, mu_fit, sigma_fit, eta_fit = popt
                s0_fit = (2.0 / XI) * np.arcsinh(eta_fit * XI / 2.0)
                y_model = asym_log_normal(x_fit, *popt)
                err = np.where(y_fit > 0, np.sqrt(y_fit), 1.0)
                chi2 = np.sum((y_fit - y_model) ** 2 / err ** 2)
                ndf = len(y_fit) - 4
                prob = stats.chi2.sf(chi2, ndf) if ndf > 0 else 0
                chi2_ndf = f"{chi2:.2f} / {ndf}"

                x_curve = np.linspace(fit_lo, fit_hi, 300)
                curve_vals = asym_log_normal(x_curve, *popt)
                ax.plot(x_curve, curve_vals, "r-", linewidth=1.5, label="Asymmetric LogNormal fit")
                e_res = sigma_fit / mu_fit if mu_fit else 0
                print(f"Asymmetric LogNormal: μ={mu_fit:.2f} MeV, σ={sigma_fit:.2f} MeV, η={eta_fit:.4f}, N={N_fit:.0f}")
                print(f"E_res = σ/E = {e_res:.4f}")
            except Exception as e:
                print(f"Fit failed: {e}")

    integral = float(np.sum(counts))
    stats_lines = [
        f"Events (w/ fit): {n_with_fit}",
        f"Entries: {entries}",
        f"Mean: {mean_edep:.2f}",
        f"Std Dev: {std_edep:.2f}",
        f"Underflow: {int(underflow)}",
        f"Overflow: {int(overflow)}",
        f"Integral: {integral:.2f}" if weight != 1.0 else f"Integral: {entries}",
        f"Skewness: {skew_edep:.3f}",
    ]
    if weight != 1.0:
        stats_lines.insert(1, f"Weight: {weight:.4e}")
    if chi2_ndf is not None:
        stats_lines.extend([f"χ²/ndf: {chi2_ndf}", f"Prob: {prob:.4f}"])
        if eta_fit is not None:
            stats_lines.append(f"η: {eta_fit:.4f}")
        if sigma_fit is not None:
            stats_lines.append(f"σ: {sigma_fit:.3f}")
        if mu_fit is not None:
            stats_lines.append(f"μ: {mu_fit:.2f}")
        if N_fit is not None:
            stats_lines.append(f"N: {N_fit:.0f}")

    ax.text(0.14, 0.98, "\n".join(stats_lines), transform=ax.transAxes, fontsize=9,
            va="top", family="monospace",
            bbox=dict(boxstyle="round", facecolor="white", alpha=0.9))

    ax.set_xlabel("E [MeV]")
    ax.set_ylabel(f"Events / {bin_width} MeV" if weight != 1.0 else f"Entries / {bin_width} MeV")
    ax.set_title("Max Calo Cluster Energy per Event", fontsize=12)
    ax.set_xlim(x_lo, x_hi)
    ax.grid(True, alpha=0.3)
    plt.tight_layout()
    out = os.path.join(plot_dir, output_name + "_calo_edep.png")
    plt.savefig(out, dpi=150)
    print(f"Saved: {out}")
    plt.close()


def process_file(input_file):
    """Process one ROOT file and save calo edep plot. Returns True on success."""
    result = read_file(input_file)
    if result is None:
        return False
    max_edep, n_events, n_with_fit = result
    base = os.path.splitext(os.path.basename(input_file))[0]
    make_plot(max_edep, n_with_fit, base)
    return True


def main():
    # Parse flags
    do_fit = "--no-fit" not in sys.argv
    logy = "--logy" in sys.argv
    weight = 1.0
    raw_args = sys.argv[1:]
    # Extract --weight value and remove both flag and value
    skip_next = False
    args = []
    for i, a in enumerate(raw_args):
        if skip_next:
            skip_next = False
            continue
        if a == "--weight" and i + 1 < len(raw_args):
            weight = float(raw_args[i + 1])
            skip_next = True
            continue
        if a in ("--no-fit", "--logy"):
            continue
        args.append(a)

    if len(args) > 0:
        arg = args[0]
        if arg.endswith(".txt") or arg.endswith(".list"):
            with open(arg) as f:
                input_files = [line.strip() for line in f if line.strip()]
        else:
            input_files = [p for p in args if p.strip()]
    else:
        input_files = ["nts.owner.description.version.sequencer.root"]

    # Clean up paths
    cleaned = []
    for path in input_files:
        path = path.strip()
        if not path or path.startswith("#"):
            continue
        if path.split()[0].isdigit() and len(path.split()) >= 2:
            path = path.split(None, 1)[1]
        cleaned.append(path)

    if len(cleaned) == 1:
        # Single file: one plot
        print(f"--- [1/1] {cleaned[0]} ---")
        result = read_file(cleaned[0])
        if result is not None:
            max_edep, n_events, n_with_fit = result
            base = os.path.splitext(os.path.basename(cleaned[0]))[0]
            make_plot(max_edep, n_with_fit, base, do_fit=do_fit, weight=weight, logy=logy)
    else:
        # Multiple files: combine into single plot
        all_edep = []
        total_events = 0
        total_with_fit = 0
        for i, path in enumerate(cleaned):
            print(f"--- [{i+1}/{len(cleaned)}] {path} ---")
            result = read_file(path)
            if result is not None:
                max_edep, n_events, n_with_fit = result
                all_edep.append(max_edep)
                total_events += n_events
                total_with_fit += n_with_fit
        if all_edep:
            combined = np.concatenate(all_edep)
            print(f"\n=== Combined: {total_events} events, {total_with_fit} with fit, {len(cleaned)} files ===")
            # Derive output name from list file or first file's dataset name
            if args[0].endswith((".txt", ".list")):
                base = os.path.splitext(os.path.basename(args[0]))[0]
            else:
                base = os.path.splitext(os.path.basename(cleaned[0]))[0] + f"_combined_{len(cleaned)}files"
            make_plot(combined, total_with_fit, base, do_fit=do_fit, weight=weight, logy=logy)


if __name__ == "__main__":
    main()
