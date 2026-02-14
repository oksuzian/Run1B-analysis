#!/usr/bin/env python3
"""
StrawDigi plots: origin (PDG, process, momentum, timing) and count comparison.

Subcommands:
  origin  - From DigiOriginDiag TTree (digi_origin_run1b.root). Plots: digi_origin, digi_origin_hadElastic_momentum, digi_origin_timing.
  count   - From ReadStrawDigiReco count_*.root. Plots: digi_comparison, digi_vs_time.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import uproot
import matplotlib.pyplot as plt

PDG_LABELS = {
    11: r"$e^{-}$", -11: r"$e^{+}$", 13: r"$\mu^{-}$", -13: r"$\mu^{+}$",
    22: r"$\gamma$", 111: r"$\pi^{0}$", 211: r"$\pi^{+}$", -211: r"$\pi^{-}$",
    2212: r"$p$", -2212: r"$\bar{p}$", 321: r"$K^{+}$", -321: r"$K^{-}$",
}

PROC_LABELS = {
    0: "unknown", 12: "compt", 13: "conv", 14: "Decay", 16: "eBrem", 17: "eIoni",
    30: "muIoni", 31: "muMinusCaptureAtRest", 34: "nCapture", 51: "Transportation",
    54: "mu2ePrimary", 55: "mu2eSpecialCutsProcess", 56: "hadElastic", 57: "CoulombScat",
    114: "DIO", 164: "truncated", 165: "mu2eMuonCaptureAtRest", 166: "mu2eMuonDecayAtRest",
    167: "mu2eCeMinusEndpoint", 168: "mu2eCeMinusLeadingLog", 169: "mu2eCePlusEndpoint",
    170: "mu2eDIOLeadingLog", 171: "mu2eInternalRMC", 172: "mu2eExternalRMC",
    173: "mu2eFlateMinus", 174: "mu2eFlatePlus", 175: "mu2eFlatPhoton",
    176: "mu2eCePlusLeadingLog", 177: "mu2ePionCaptureAtRest", 186: "uninitialized", 187: "NoProcess",
}

OVERLAY_SERIES = [(56, "hadElastic", "teal", "darkgreen"), (114, "DIO", "C1", "darkorange"), (166, "Decay at rest", "C2", "darkgreen")]
LABEL_BBOX = dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="gray", alpha=0.92)
N_TOP_LABELS = 5

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent
DEFAULT_OUT = SCRIPT_DIR / "plots"


def _style(ax, xlabel, ylabel, title):
    ax.tick_params(axis="both", labelsize=11)
    ax.set_xlabel(xlabel, fontsize=12)
    ax.set_ylabel(ylabel, fontsize=12)
    ax.set_title(title, fontsize=13)
    ax.grid(True, alpha=0.3)


def _save(fig, out_dir, stem, dpi=150):
    for ext in ["pdf", "png"]:
        fig.savefig(out_dir / f"{stem}.{ext}", bbox_inches="tight", dpi=dpi if ext == "png" else None)
    print("Saved", out_dir / f"{stem}.pdf", "and", f"{stem}.png")


# ----- origin (DigiOriginDiag TTree) -----

def find_tree(f):
    for path in ["digiOrigin/digiOrigin;1", "digiOrigin/digiOrigin", "digiOrigin;1", "digiOrigin"]:
        try:
            obj = f[path]
            if hasattr(obj, "num_entries"):
                return obj
        except Exception:
            pass
    for key in (f.keys(recursive=True) if hasattr(f, "keys") else []):
        if "digiOrigin" in key:
            try:
                obj = f[key]
                if hasattr(obj, "num_entries"):
                    return obj
            except Exception:
                pass
    return None


def _arr(tree, name):
    return np.asarray(tree[name].array(library="np")) if name in tree.keys() else None


def _annotate_top(ax, centers, vals, labels_dict, n=N_TOP_LABELS, rotation=0):
    for idx in np.argsort(vals)[::-1][:n]:
        if vals[idx] <= 0:
            break
        code = int(round(centers[idx]))
        label = labels_dict.get(code, str(code))
        ax.annotate(label, (centers[idx], vals[idx]), fontsize=11 if rotation == 0 else 10, ha="center", rotation=rotation, bbox=LABEL_BBOX)


def _overlay_plot(ax, proc_arr, values, edges, xlabel, title):
    any_data = False
    for proc_code, label, color, edge in OVERLAY_SERIES:
        sel = values[proc_arr == proc_code]
        if sel.size > 0:
            any_data = True
            ax.hist(sel, bins=edges, label=f"{label} (n={sel.size})", color=color, edgecolor=edge, alpha=0.6, histtype="stepfilled")
    if any_data:
        _style(ax, xlabel, "Number of digis", title)
        ax.legend(loc="upper right", fontsize=10)
    return any_data


def cmd_origin(args):
    out_dir = Path(args.output_dir or DEFAULT_OUT)
    out_dir.mkdir(parents=True, exist_ok=True)
    path = Path(args.input)
    if not path.is_file():
        for alt in [SCRIPT_DIR / "digi_origin_run1b.root", REPO_ROOT / "digi_origin_run1b.root"]:
            if alt.is_file():
                path = alt
                break
        else:
            print(f"Cannot open {args.input}. Run: mu2e -c analysis/digi_origin_run1b.fcl", file=sys.stderr)
            sys.exit(1)

    f = uproot.open(path)
    tree = find_tree(f)
    if tree is None:
        print("No digiOrigin TTree in", path, file=sys.stderr)
        f.close()
        sys.exit(1)

    pdg_arr = _arr(tree, "pdg")
    p_arr = _arr(tree, "p")
    proc_arr = _arr(tree, "proc")
    time_arr = _arr(tree, "time")
    pdg_edges = np.arange(-200.5, 201.5, 1.0)
    mom_edges = np.linspace(0, 120, 101)
    proc_edges = np.arange(-0.5, 200.5, 1.0)
    pdg_vals, _ = np.histogram(pdg_arr, bins=pdg_edges)
    mom_vals, _ = np.histogram(p_arr, bins=mom_edges)
    proc_vals = np.histogram(proc_arr, bins=proc_edges)[0] if proc_arr is not None else np.zeros(len(proc_edges) - 1)

    fig, axes = plt.subplots(1, 3, figsize=(14, 5))
    centers = (pdg_edges[:-1] + pdg_edges[1:]) / 2
    axes[0].bar(centers, pdg_vals, width=pdg_edges[1] - pdg_edges[0], align="center", color="steelblue", edgecolor="navy", alpha=0.8)
    _style(axes[0], "PDG code", "Number of digis", "StrawDigi origin: particle type (PDG)")
    _annotate_top(axes[0], centers, pdg_vals, PDG_LABELS)
    proc_centers = (proc_edges[:-1] + proc_edges[1:]) / 2
    axes[1].bar(proc_centers, proc_vals, width=1.0, align="center", color="coral", edgecolor="darkred", alpha=0.8)
    used = np.where(proc_vals > 0)[0]
    if len(used):
        axes[1].set_xlim(max(0, proc_centers[used.min()] - 2), min(200, proc_centers[used.max()] + 12))
    _style(axes[1], "Process code", "Number of digis", "StrawDigi origin: creation process")
    _annotate_top(axes[1], proc_centers, proc_vals, PROC_LABELS, rotation=45)
    axes[2].step(mom_edges[:-1], mom_vals, where="post", color="green", linewidth=1.2)
    axes[2].fill_between(np.repeat(mom_edges, 2)[1:-1], np.repeat(mom_vals, 2), alpha=0.3, color="green")
    _style(axes[2], "p (MeV/c)", "Number of digis", "StrawDigi origin: momentum")
    plt.tight_layout()
    _save(fig, out_dir, "digi_origin")
    plt.close()

    if proc_arr is not None:
        fig2, ax2 = plt.subplots(1, 1, figsize=(8, 5))
        if _overlay_plot(ax2, proc_arr, p_arr, np.linspace(0, 120, 61), "p (MeV/c)", "StrawDigi origin: momentum by creation process"):
            plt.tight_layout()
            _save(fig2, out_dir, "digi_origin_hadElastic_momentum")
        plt.close(fig2)
    if time_arr is not None and proc_arr is not None:
        fig3, ax3 = plt.subplots(1, 1, figsize=(8, 5))
        if _overlay_plot(ax3, proc_arr, time_arr, np.linspace(0, 2000, 101), "Cluster time (ns)", "StrawDigi origin: cluster time by creation process"):
            plt.tight_layout()
            _save(fig3, out_dir, "digi_origin_timing")
        plt.close(fig3)
    f.close()


# ----- count (ReadStrawDigiReco count_*.root) -----

def _get_hist(f, path, fallback=None):
    for p in [path, fallback]:
        if p is None:
            continue
        try:
            h = f[p]
            return np.asarray(h.axis().edges()), np.asarray(h.values())
        except Exception:
            pass
    return None


def _resolve_count_path(p):
    path = Path(p)
    if path.is_file():
        return path
    for base in [Path.cwd(), SCRIPT_DIR, REPO_ROOT]:
        if (base / path.name).is_file():
            return base / path.name
    return path


def cmd_count(args):
    out_dir = Path(args.output_dir or DEFAULT_OUT)
    out_dir.mkdir(parents=True, exist_ok=True)
    run1b = _resolve_count_path(args.run1b)
    mdc = _resolve_count_path(args.mdc)
    root_files = []
    if run1b.is_file():
        root_files.append(("Run1B MixLow", run1b))
    if mdc.is_file():
        root_files.append(("MDC2025af Mix1BB", mdc))
    if not root_files:
        print("No count_*.root found. Run: mu2e -c count_digis_run1b.fcl and count_digis_mdc.fcl", file=sys.stderr)
        sys.exit(1)

    colors = {"Run1B MixLow": "C0", "MDC2025af Mix1BB": "C1"}

    fig, ax = plt.subplots(1, 1, figsize=(9, 5))
    for label, path in root_files:
        with uproot.open(path) as f:
            out = _get_hist(f, "readStrawDigis/hNDigis1;1", "readStrawDigis/hNDigis1")
        if out is None:
            continue
        edges, vals = out
        ax.step(edges[:-1], vals, where="post", label=label, color=colors.get(label, "C0"), linewidth=1.5)
        ax.fill_between(np.repeat(edges, 2)[1:-1], np.repeat(vals, 2), alpha=0.2, color=colors.get(label, "C0"))
    _style(ax, "StrawDigis per event", "Events", "StrawDigi multiplicity comparison")
    ax.legend(loc="upper right", fontsize=10)
    plt.tight_layout()
    _save(fig, out_dir, "digi_comparison")
    plt.close()

    fig, ax = plt.subplots(1, 1, figsize=(9, 5))
    for label, path in root_files:
        with uproot.open(path) as f:
            out = _get_hist(f, "readStrawDigis/DigiTime0;1", "readStrawDigis/DigiTime0")
        if out is None:
            continue
        edges, vals = out
        ax.step(edges[:-1], vals, where="post", label=label, color=colors.get(label, "C0"), linewidth=1)
        ax.fill_between(np.repeat(edges, 2)[1:-1], np.repeat(vals, 2), alpha=0.2, color=colors.get(label, "C0"))
    _style(ax, "Time (TDC)", "Number of digis", "StrawDigi count vs time (TDC end 0)")
    ax.legend(loc="upper right", fontsize=10)
    plt.tight_layout()
    _save(fig, out_dir, "digi_vs_time")
    plt.close()


def main():
    parser = argparse.ArgumentParser(
        description="StrawDigi plots: origin (TTree) or count (histograms). Default: origin.",
        epilog="Examples:  %(prog)s  |  %(prog)s origin [file.root]  |  %(prog)s count [--run1b ...] [--mdc ...]",
    )
    parser.add_argument("arg1", nargs="?", default=None, help="Subcommand (origin|count) or input ROOT file for origin")
    parser.add_argument("arg2", nargs="?", default=None, help="Input ROOT file when arg1 is 'origin'")
    parser.add_argument("-o", "--output-dir", default=None, help=f"Output directory (default: {DEFAULT_OUT})")
    parser.add_argument("--run1b", default="count_run1b.root", help="For count: count_run1b.root path")
    parser.add_argument("--mdc", default="count_mdc.root", help="For count: count_mdc.root path")
    args = parser.parse_args()

    if args.arg1 in ("origin", "count"):
        cmd, input_file = args.arg1, args.arg2
    else:
        cmd, input_file = "origin", args.arg1

    if cmd == "origin":
        args.input = input_file or "digi_origin_run1b.root"
        cmd_origin(args)
    else:
        cmd_count(args)


if __name__ == "__main__":
    main()
