# Gencount-Based Normalization

## Problem

The previous normalization method divided expected yield by the number of **reconstructed** events (`n_nts`):

```python
weight = ce_yield(rue) / n_nts  # WRONG - inflates weight by 1/acceptance
```

This does NOT properly account for acceptance because:
- `n_nts` is the number of events after reconstruction and selection
- The acceptance is already applied to the data, so it shouldn't also inflate the weight
- This makes the weight too large by a factor of `1/acceptance`

## Solution

Use the total number of **generated** events from SAM metadata (`dh.gencount`):

```python
weight = ce_yield(rue) / gencount  # CORRECT - acceptance is implicit
```

This properly accounts for acceptance because:
- `gencount` is the total number of events generated in the simulation
- Only reconstructed events survive in your ntuple, so acceptance is implicit
- The weight correctly normalizes the MC to the expected yield

## Gencount via genFilterEff (prodtools)

Gencount is obtained using **analysis/gencount.py** (genFilterEff). Pass a SAM **dataset name**; **nts.\*.root** is allowed (resolved to parent mcs automatically).

### `gencount.get_total_gencount(dataset_name)`

```python
from gencount import get_total_gencount

total = get_total_gencount("mcs.mu2e.CeEndpointMixLowTriggerable-KL.Run1B-001.art")
total = get_total_gencount("nts.mu2e.CeEndpointMixLowTriggerable-KL.Run1B-001.root")  # uses parent mcs
```

- Requires prodtools in PATH (`source .../prodtools/.../setup.sh`).
- Falls back to `samweb list-files` + `get-metadata` if genFilterEff is missing.

### `normalization.Norm` with dataset or gencount

```python
from normalization import Norm

norm = Norm(run=1440, mode='Low', weeks=1)

# Pass SAM dataset name (mcs.*.art or nts.*.root; gencount.py resolves nts to parent)
weight_dio = norm.dio_weight_from_gencount(emin=90, dataset="nts.mu2e.DIOtail90_infMixLowTriggerable-KL.Run1B-001.root")
weight_ce = norm.ce_weight_from_gencount(rue=1e-9, dataset="nts.mu2e.CeEndpointMixLowTriggerable-KL.Run1B-001.root")

# Or pass precomputed gencount
gencount = get_total_gencount("mcs.mu2e.CeEndpointMixLowTriggerable-KL.Run1B-001.art")
weight_ce = norm.ce_weight_from_gencount(rue=1e-9, gencount=gencount)
```

## Usage

### 1. Get gencount from command line

```bash
mu2einit && muse setup ops
source /cvmfs/mu2e.opensciencegrid.org/bin/prodtools/v1.5.7/bin/setup.sh
cd analysis
python gencount.py mcs.mu2e.CeEndpointMixLowTriggerable-KL.Run1B-001.art
```

### 2. Use in normalization scripts

Pass the SAM dataset name for the sample (e.g. mcs or nts dataset that has `dh.gencount`):

```python
# OLD (incorrect):
weight = norm.ce_weight(n_nts=2889127, rue=1e-9)  # Don't use this!

# NEW (correct):
weight = norm.ce_weight_from_gencount(
    rue=1e-9,
    dataset="mcs.mu2e.CeEndpointMixLowTriggerable-KL.Run1B-001.art"
)
```

### 3. Test the difference

Set `ce_dataset` in `test_gencount_norm.py` to your CE mcs dataset name, then:

```bash
cd analysis
python test_gencount_norm.py
```

Shows weight from old method (n_nts) vs new method (gencount via genFilterEff), ratio, and implied acceptance.

## Impact on Sensitivity

If your acceptance is ~6% (typical for KL fit + quality cuts), then:

```
Old weight / New weight = 1 / 0.06 ≈ 17
```

Your current sensitivity estimates are **too optimistic by ~factor of 17**!

The correct SES should be:

```
SES_correct = SES_old × (gencount / n_nts)
            = SES_old × (1 / acceptance)
```

## Files

- `analysis/gencount.py` - `get_total_gencount(dataset)` via genFilterEff
- `analysis/normalization.py` - `dio_weight_from_gencount(..., dataset=)`, `ce_weight_from_gencount(..., dataset=)`
- `analysis/test_gencount_norm.py` - Test script
- `analysis/GENCOUNT_NORMALIZATION.md` - This documentation

## How gencount is calculated (prodtools / Offline)

### In the art file (source of truth)

1. **GenEventCounter** (`Offline/EventGenerator/src/GenEventCounter_module.cc`) runs in the generate stage:
   - It is in `generateSequence` in `Production/JobConfig/common/prolog.fcl`: `[ generate, genCounter ]`.
   - It increments a counter in `produce(art::Event&)` for every event (before any filters).
   - In `endSubRun()` it puts one `GenEventCount` product per SubRun with that count.
   - So **gencount = number of events generated in that (sub)run, before filters**.

2. **GenEventCount** (`Offline/MCDataProducts/inc/GenEventCount.hh`) is a simple wrapper holding `unsigned long count_`. It is persisted in the art file’s **SubRun** tree.

3. **Downstream stages** (e.g. digi, reco) do not re-count; they keep the `GenEventCount` product (see `Production/JobConfig/primary/prolog.fcl`: `"keep mu2e::GenEventCount_*_*_*"`). So the **mcs** (and later **nts**) files inherit the same count from the **primary** (or earlier) stage that wrote it.

### In SAM metadata (`dh.gencount`)

- When files are declared to SAM, a metadata step reads the art file and sets **`dh.gencount`** from the art content (sum of `GenEventCount` over subruns, or equivalent). Your `analysis/gencount.py` then uses **`samweb get-metadata <file>`** and parses `dh.gencount` from that output.

### How Production uses gencount

- **Ensemble scripts** (`Production/JobConfig/ensemble/python/run_si.py`, `make_template_fcl.py`) get gencount from the **art/ROOT file**, not from SAM: they open the `.art` file, read the `SubRuns` TTree, find the `mu2e::GenEventCount` branch, and sum `product().count()` over subruns. That matches the same number as `dh.gencount` once the file is declared.

- **POMS script** `Production/Scripts/POMS/samDatasetsSummary.sh` gets gencount from **SAM**: it samples the first N files with `samweb get-metadata` and `awk '/dh.gencount/ {print $2}'`, then **extrapolates** `generated = (sample_sum / sample_files) * nfiles` instead of summing every file.

- **Our `gencount.py`** sums **every** file’s parent mcs `dh.gencount` via samweb (no sampling), so we get the exact total for the file list.

### Summary

| Source              | What it is |
|---------------------|------------|
| GenEventCounter     | Counts events in `produce()` before filters; writes one `GenEventCount` per SubRun. |
| art/ROOT SubRuns    | Contains `GenEventCount`; sum over subruns = gencount for that file. |
| SAM `dh.gencount`   | Declared from art file; same number per file. |
| run_si.py / make_template_fcl | Read gencount from art file (SubRuns tree). |
| samDatasetsSummary.sh | Reads `dh.gencount` from SAM, extrapolates from a sample of files. |
| analysis/gencount.py | get_total_gencount(dataset): genFilterEff; nts.*.root resolved to parent mcs. |

## Comparison with Production

This matches the official Production normalization in:
```
Production/JobConfig/ensemble/python/normalizations.py
```

The `ce_normalization()` function there calculates expected yield and divides by **generated** events, not reconstructed events.
