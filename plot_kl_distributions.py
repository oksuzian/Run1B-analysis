"""Plot calo and tracker/KL distributions from EventNtuple. Usage: python plot_kl_distributions.py [file.root]"""
import sys
import os
import uproot
import awkward as ak
import numpy as np
import matplotlib.pyplot as plt

# Plots go to analysis/plots/ (next to this script)
_script_dir = os.path.dirname(os.path.abspath(__file__))
plot_dir = os.path.join(_script_dir, 'plots')
os.makedirs(plot_dir, exist_ok=True)

input_file = sys.argv[1] if len(sys.argv) > 1 else 'nts.mu2e.CeEndpointOnSpillTriggerable_KL.Run1Baa_best_v1_1.001440_00000011.root'
# If path is relative, try relative to parent (Run1B) when run from analysis/
if not os.path.isfile(input_file) and not input_file.startswith('/pnfs/'):
    parent_path = os.path.join(os.path.dirname(_script_dir), input_file)
    if os.path.isfile(parent_path):
        input_file = parent_path
    else:
        print(f"File not found: {input_file}")
        sys.exit(1)

f = uproot.open(input_file)
tree = f['EventNtuple/ntuple']

calo = tree.arrays(filter_name="caloclusters/*")
hc = tree.arrays(filter_name="hitcount/*")
tcnt = tree.arrays(filter_name="tcnt*")
trk = tree.arrays(filter_name="trk/*")
segpars = tree.arrays(filter_name="trksegpars_kl")

# Event cut: max cluster edep > 60 MeV, 600 <= max cluster time < 1650 ns
total_edep = ak.sum(calo["caloclusters.energyDep_"], axis=1)
max_cl_edep = ak.max(calo["caloclusters.energyDep_"], axis=1)
max_cl_time = ak.max(calo["caloclusters.time_"], axis=1)
sel = (max_cl_edep > 60) & (max_cl_time >= 600) & (max_cl_time < 1650)
# For cluster time histogram only: use events with lower cut (no upper) so peak + tail are visible
sel_time = (max_cl_edep > 60) & (max_cl_time >= 600)

# Calo (selected events); cluster-level cut: only clusters with energy > 60 MeV
evt_edep = total_edep[sel]
calo_sel = {k: calo[k][sel] for k in calo.fields}
calo_sel_time = {k: calo[k][sel_time] for k in calo.fields}
cl_mask = calo_sel["caloclusters.energyDep_"] > 60
cl_mask_time = calo_sel_time["caloclusters.energyDep_"] > 60
cl_edep = ak.flatten(calo_sel["caloclusters.energyDep_"][cl_mask])
cl_time = ak.flatten(calo_sel_time["caloclusters.time_"][cl_mask_time])
cl_size = ak.flatten(calo_sel["caloclusters.size_"][cl_mask])
cl_cog = ak.flatten(calo_sel["caloclusters.cog_.data[3]"][cl_mask])
cl_x, cl_y = cl_cog[:, 0], cl_cog[:, 1]
ncl_per_evt = ak.sum(cl_mask, axis=1)

# Tracker
nsd = hc["nsd"][sel]
nesel = hc["nesel"][sel]
ntrk_evt = tcnt["tcnt.ntrk"][sel]
trk_nhits = ak.flatten(trk["trk.nactive"][sel])
trk_chisq = ak.flatten(trk["trk.chisq"][sel])
trk_ndof = ak.flatten(trk["trk.ndof"][sel])
trk_nplanes = ak.flatten(trk["trk.nplanes"][sel])
segpars_flat = ak.flatten(segpars["trksegpars_kl"][sel])
has_seg = ak.num(segpars_flat) > 0
first_par = segpars_flat[has_seg][:, 0]
kl_d0 = first_par["d0"]
kl_theta = first_par["theta"]
kl_t0 = first_par["t0"]

n_total = len(sel)
nevt, ncl, ntrk = int(ak.sum(sel)), len(cl_edep), len(trk_nhits)
print(f"Events: {nevt} / {n_total} (selected), Clusters: {ncl}, Tracks: {ntrk}")
if n_total > 0:
    print(f"  Selection efficiency: {100.0 * nevt / n_total:.1f}% (max cluster edep>60 MeV, 600<=time<1650 ns)")

base = os.path.splitext(os.path.basename(input_file))[0]

# --- Calo: 2x3 panels (all original) ---
fig, ax = plt.subplots(2, 3, figsize=(15, 8))
fig.suptitle(f'Calorimeter ({nevt} evts, {ncl} clusters)', fontsize=14)
ax[0,0].hist(ak.to_numpy(evt_edep), bins=100, range=(60, 110), histtype='step', color='blue')
ax[0,0].set_xlabel('Total calo edep [MeV]'); ax[0,0].set_ylabel('Events'); ax[0,0].set_title('Total Calo Energy per Event')
ax[0,1].hist(ak.to_numpy(cl_edep), bins=100, range=(60, 110), histtype='step', color='blue')
ax[0,1].set_xlabel('Cluster edep [MeV]'); ax[0,1].set_ylabel('Clusters'); ax[0,1].set_title('Cluster Energy (>60 MeV)')
ax[0,2].hist(ak.to_numpy(cl_time), bins=100, range=(400, 2000), histtype='step', color='blue')
ax[0,2].axvline(600, color='gray', ls='--', alpha=0.7); ax[0,2].axvline(1650, color='gray', ls='--', alpha=0.7)
ax[0,2].set_xlabel('Cluster time [ns]'); ax[0,2].set_ylabel('Clusters'); ax[0,2].set_title('Cluster Time')
ax[1,0].scatter(ak.to_numpy(cl_x), ak.to_numpy(cl_y), s=1, alpha=0.5)
ax[1,0].set_xlabel('x [mm]'); ax[1,0].set_ylabel('y [mm]'); ax[1,0].set_title('Cluster Position (x vs y)'); ax[1,0].set_aspect('equal')
ax[1,1].hist(ak.to_numpy(cl_size), bins=20, range=(0, 20), histtype='step', color='blue')
ax[1,1].set_xlabel('Cluster size [hits]'); ax[1,1].set_ylabel('Clusters'); ax[1,1].set_title('Cluster Size')
ax[1,2].hist(ak.to_numpy(ncl_per_evt), bins=10, range=(0, 10), histtype='step', color='blue')
ax[1,2].set_xlabel('N clusters'); ax[1,2].set_ylabel('Events'); ax[1,2].set_title('Clusters per Event')
plt.tight_layout()
fig.savefig(os.path.join(plot_dir, f'{base}_calo_distributions.png'), dpi=150, bbox_inches='tight')
plt.close(fig)
print(f'Saved: {plot_dir}/{base}_calo_distributions.png')

# --- Tracker: 3x3 panels (all original) ---
fig, ax = plt.subplots(3, 3, figsize=(15, 12))
fig.suptitle(f'Tracker + KL ({nevt} evts, {ntrk} tracks)', fontsize=14)
trk_color = 'red'
# Data-driven upper limit for nsd/nesel to avoid overflow (was fixed 0–120)
nsd_np, nesel_np = ak.to_numpy(nsd), ak.to_numpy(nesel)
def _safe_max(arr, default=120):
    if len(arr) == 0:
        return default
    m = ak.max(arr)
    return int(m) + 10 if m is not None else default
hit_upper = max(120, _safe_max(nsd), _safe_max(nesel))
hit_bins = min(80, max(40, hit_upper // 2))
ax[0,0].hist(nsd_np, bins=hit_bins, range=(0, hit_upper), histtype='step', color=trk_color)
ax[0,0].set_xlabel('N straw digis'); ax[0,0].set_ylabel('Events'); ax[0,0].set_title('Straw Digis per Event')
ax[0,1].hist(nesel_np, bins=hit_bins, range=(0, hit_upper), histtype='step', color=trk_color)
ax[0,1].set_xlabel('N energy-selected hits'); ax[0,1].set_ylabel('Events'); ax[0,1].set_title('Energy-Selected Hits per Event')
# Integer bins for n tracks; range 0–14 to avoid overflow (was 0–4 only)
ax[0,2].hist(ak.to_numpy(ntrk_evt), bins=15, range=(-0.5, 14.5), histtype='step', color=trk_color)
ax[0,2].set_xlabel('N tracks'); ax[0,2].set_ylabel('Events'); ax[0,2].set_title(f'Tracks per Event (total: {ntrk})')
ax[1,0].hist(ak.to_numpy(trk_nhits), bins=50, range=(0, 70), histtype='step', color=trk_color)
ax[1,0].set_xlabel('N active hits'); ax[1,0].set_ylabel('Tracks'); ax[1,0].set_title('Active Hits per Track')
valid = trk_ndof > 0
ax[1,1].hist(ak.to_numpy(trk_chisq[valid] / trk_ndof[valid]), bins=50, range=(0, 10), histtype='step', color=trk_color)
ax[1,1].set_xlabel(r'$\chi^2$/ndof'); ax[1,1].set_ylabel('Tracks'); ax[1,1].set_title(r'Track $\chi^2$/ndof')
ax[1,2].hist(ak.to_numpy(trk_nplanes), bins=36, range=(0, 36), histtype='step', color=trk_color)
ax[1,2].set_xlabel('N planes'); ax[1,2].set_ylabel('Tracks'); ax[1,2].set_title('Planes per Track')
ax[2,0].hist(ak.to_numpy(kl_d0), bins=100, range=(-600, 600), histtype='step', color=trk_color)
ax[2,0].set_xlabel('d0 [mm]'); ax[2,0].set_ylabel('Tracks'); ax[2,0].set_title('Impact Parameter (d0)')
ax[2,1].hist(ak.to_numpy(kl_theta), bins=100, range=(0, np.pi), histtype='step', color=trk_color)
ax[2,1].set_xlabel(r'$\theta$ [rad]'); ax[2,1].set_ylabel('Tracks'); ax[2,1].set_title(r'Polar Angle ($\theta$)')
t0_np = ak.to_numpy(kl_t0)
if len(t0_np) > 0:
    r = (max(0, t0_np.min() - 50), min(2000, t0_np.max() + 50))
    ax[2,2].hist(t0_np, bins=100, range=r, histtype='step', color=trk_color)
ax[2,2].set_xlabel('t0 [ns]'); ax[2,2].set_ylabel('Tracks'); ax[2,2].set_title('Track Time (t0) - KL fit')
plt.tight_layout()
fig.savefig(os.path.join(plot_dir, f'{base}_tracker_distributions.png'), dpi=150, bbox_inches='tight')
plt.close(fig)
print(f'Saved: {plot_dir}/{base}_tracker_distributions.png')
