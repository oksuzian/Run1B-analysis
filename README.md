# Run1B ntuple analysis

Short instructions for making plots and slides.

## Setup

```bash
mu2einit
muse setup
pyenv ana
```

## How to make plots

### Distribution plots (`plot_kl_distributions.py`)

From the **Run1B** directory:

```bash
python analysis/plot_kl_distributions.py <ntuple.root>
```

- **Input:** EventNtuple ROOT file (e.g. `nts.mu2e.CeEndpointMixLowTriggerable-KL.Run1Bab2_best_v1_2.root`).
- **Output:** `analysis/plots/<basename>_calo_distributions.png` and `_tracker_distributions.png`.
- **Cuts:** Max cluster edep > 60 MeV, cluster time 600–1650 ns; cluster-level energy > 60 MeV.

Example for all three datasets:

```bash
python analysis/plot_kl_distributions.py nts.mu2e.DIOtail80MixLowTriggerable-KL.Run1Bab2_best_v1_2.root
python analysis/plot_kl_distributions.py nts.mu2e.NoPrimaryMixLowTriggerable-KL.Run1Bab2_best_v1_2.root
python analysis/plot_kl_distributions.py nts.mu2e.CeEndpointMixLowTriggerable-KL.Run1Bab2_best_v1_2.root
```

### Calo energy deposition (`plot_calo_edep_nts.py`)

Plots max calo cluster energy per event (20–110 MeV) with asymmetric log-normal fit.

From the **Run1B** directory:

```bash
python analysis/plot_calo_edep_nts.py <ntuple.root>
```

- **Input:** EventNtuple ROOT file.
- **Output:** `analysis/plots/<basename>_calo_edep.png`.
- **Features:** Histogram of max cluster energy (20–110 MeV), asymmetric log-normal fit (65–100 MeV), statistics box, efficiency for E ≥ 85 MeV.

Example:

```bash
python analysis/plot_calo_edep_nts.py nts.mu2e.CeEndpointOnSpillTriggerable-KL.Run1Bab2_best_v1_2.root
```

## StrawDigi plots (`plot_digi_origin.py`)

One script, two modes:

### Origin (DigiOriginDiag TTree)

- **FCL:** `analysis/digi_origin_run1b.fcl` — writes **digiOrigin** TTree (run, subrun, evt, pdg, proc, p, time, strawId). Run: `mu2e -c analysis/digi_origin_run1b.fcl` → `analysis/digi_origin_run1b.root`.
- **Plots:** digi_origin (PDG, process, momentum), digi_origin_hadElastic_momentum, digi_origin_timing.
  ```bash
  python analysis/plot_digi_origin.py [file.root]          # default: origin
  python analysis/plot_digi_origin.py origin [file.root]
  ```
  `-o <dir>` sets output directory (default: analysis/plots).

### Count (ReadStrawDigiReco count_*.root)

- **Input:** `count_run1b.root` and `count_mdc.root` (from `count_digis_run1b.fcl`, `count_digis_mdc.fcl`). Paths resolved from cwd, then analysis/, then repo root.
- **Plots:** digi_comparison (StrawDigis per event), digi_vs_time (digis vs TDC).
  ```bash
  python analysis/plot_digi_origin.py count [--run1b count_run1b.root] [--mdc count_mdc.root] [-o analysis/plots]
  ```

## Normalization

### Overview

To normalize MC to a given running period, compute a per-event weight:

```
weight = N_physics / N_nts_with_fit
```

where `N_physics` is the expected number of physics events and `N_nts_with_fit` is the number of events with a KL fit in the nts dataset.

### Quick method: `plot_calo_edep_pyutils.py` (recommended)

The pyutils-based plotting script computes normalization automatically using `--mode` and `--weeks`:

```bash
mu2einit
muse setup
pyenv ana
python analysis/plot_calo_edep_pyutils.py --mode Low --weeks 1 --logy datasets_DIOtail90_inf_KL_Run1B-001.txt
```

| Flag | Description |
|------|-------------|
| `--mode` | Beam mode: `Low` (1% of 1BB), `1BB`, `2BB` |
| `--weeks` | Number of weeks of running (default: 1) |
| `--logy` | Log scale on y-axis |

This reads SimEfficiencies from `analysis/simeff_cache.json` and computes the DIO weight for emin=90 MeV automatically. Without `--mode`, it plots raw (unnormalized) counts.

#### Updating the SimEfficiencies cache

The cache must be populated once from the conditions DB (requires `muse setup ops`):

```bash
source /cvmfs/mu2e.opensciencegrid.org/setupmu2e-art.sh
muse setup ops
python analysis/cache_simeff.py --run 1440 --purpose Sim_best --version v1_4
```

This writes `analysis/simeff_cache.json`. Add additional runs as needed:

```bash
python analysis/cache_simeff.py --run 1200 --purpose MDC2020_best --version v1_1
```

### Manual method: `calculateEvents.py` + `plot_calo_edep_nts.py`

#### Step 1: Compute expected physics events with `calculateEvents.py`

The script lives in `Production/JobConfig/ensemble/python/`. It queries the conditions DB for SimEfficiencies and computes the expected yield for a given livetime and beam mode.

```bash
source /cvmfs/mu2e.opensciencegrid.org/setupmu2e-art.sh
muse setup ops
export MUSE_WORK_DIR=/exp/mu2e/app/users/oksuzian/Run1B

cd Production/JobConfig/ensemble/python

# DIO example (90-inf MeV, 1 week of Low intensity, Run1B SimEfficiencies):
python calculateEvents.py --prc DIO --BB Low --livetime 195350 --dioemin 90 \
  --run 1440 --purpose Sim_best --dbversion v1_4
```

**Key arguments:**

| Argument | Description |
|----------|-------------|
| `--prc` | Process: `DIO`, `CeMLeadingLog`, `CePLeadingLog`, `RPC`, `RMC`, `IPAMichel`, `CRY`, `CORSIKA` |
| `--BB` | Beam mode: `Low` (1% of 1BB), `1BB`, `2BB` |
| `--livetime` | On-spill time in seconds. For 1 week: `total_time × duty_factor = 604800 × 0.323 = 195350 s` |
| `--dioemin` | DIO minimum energy cut in MeV (matches generator threshold) |
| `--run` | SimEfficiencies2 run number (default: 1200 for MDC2020) |
| `--purpose` | DB purpose (default: `MDC2020_best`; use `Sim_best` for Run1B) |
| `--dbversion` | DB version (default: `v1_1`; use `v1_4` for Run1B) |

#### Step 2: Count nts events with KL fit

Run the plot script to get the event count:

```bash
python -u analysis/plot_calo_edep_nts.py --no-fit datasets_DIOtail90_inf_KL_Run1B-001.txt
```

The output reports `N_with_fit` (events with a KL line fit), e.g. `2618214 with fit`.

#### Step 3: Compute weight and make normalized plot

```
weight = N_physics / N_nts_with_fit
```

Example for DIOtail90_inf, 1 week Low:

```
weight = 1603.36 / 2618214 = 6.1239e-04
```

Apply it:

```bash
python -u analysis/plot_calo_edep_nts.py --no-fit --logy --weight 6.1239e-04 \
  datasets_DIOtail90_inf_KL_Run1B-001.txt
```

**`plot_calo_edep_nts.py` options:**

| Flag | Description |
|------|-------------|
| `--no-fit` | Skip asymmetric log-normal fit |
| `--logy` | Log scale on y-axis |
| `--weight <value>` | Per-event weight for normalization |

### Beam modes and POT

| Mode | POT/cycle | Tcycle | Duty factor | NPOT (1 week) |
|------|-----------|--------|-------------|---------------|
| Low  | 4×10^10   | 1.33 s | 0.323       | 5.875×10^15   |
| 1BB  | 4×10^12   | 1.33 s | 0.323       | 5.875×10^17   |
| 2BB  | 8×10^12   | 1.40 s | 0.246       | 9.530×10^17   |

### Run1B vs MDC2020 SimEfficiencies

For Run1B datasets (runs 1440-1449), use `--run 1440 --purpose Sim_best --dbversion v1_4`. The default (`--run 1200`, MDC2020_best, v1_1) gives a ~63% higher stopped muon rate.

### Reference: DIO normalization formula

```
N_DIO = NPOT × stopped_mu_per_POT × DIO_per_stopped_muon × spectrum_fraction
```

where:
- `stopped_mu_per_POT = MuBeamCat_rate × MuminusStopsCat_rate × 1000` (from SimEfficiencies2)
- `DIO_per_stopped_muon = 0.391`
- `spectrum_fraction` = integral of DIO spectrum above `dioemin` / total integral

For Run1B (runs 1440-1449): `stopped_mu_per_POT = 9.561×10^-4`

### Quick reference: DIO yields (1 week, Run1B SimEfficiencies)

| Tail | Spectrum fraction | Low | 1BB |
|------|------------------|-----|-----|
| 0-inf | 1.0 | 2.20×10^12 | 2.20×10^14 |
| 60-inf | 2.75×10^-4 | 6.04×10^8 | 6.04×10^10 |
| 80-inf | 6.05×10^-8 | 1.33×10^5 | 1.33×10^7 |
| 90-inf | 7.30×10^-10 | 1.60×10^3 | 1.60×10^5 |

## Calorimeter clustering

Clusters are formed in two stages (source: `Mu2e/Offline/CaloCluster/`):

1. **Proto-clustering** (`CaloProtoClusterMaker`): BFS expansion from seed crystals
2. **Merging** (`CaloClusterMaker`): associates split-off and nearby main clusters

Default parameters (from `CaloCluster/fcl/prolog.fcl`, not overridden in Production):

| Parameter | Value | Description |
|-----------|-------|-------------|
| `deltaTime` | 2 ns | Max time difference to include/merge hits/clusters |
| `EminSeed` | 10 MeV | Min energy to seed a cluster |
| `EnoiseCut` | 1.0 MeV | Min energy to include a hit |
| `ExpandCut` | 1.0 MeV | Min energy to expand to neighbors |
| `maxDistSplit` | 150 mm | Max distance to attach split-off to main cluster |
| `maxDistMain` | 150 mm | Max distance to merge two main clusters |
| `addSecondRing` | false | Only first-ring crystal neighbors used |

## How to make slides

- **Beamer:** `analysis/slides/presentation.tex` → build with:
  ```bash
  cd analysis/slides && pdflatex presentation.tex && pdflatex presentation.tex
  ```
  Output: `analysis/slides/presentation.pdf`.

See `analysis/slides/README.md` for more detail.
