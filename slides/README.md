# Run1B distribution slides

Beamer (LaTeX) slide deck for calo/tracker/KL ntuple distributions (in `analysis/slides/`).

## Beamer

- **Source:** `analysis/slides/presentation.tex`
- **Build:** From `analysis/slides/` run:
  ```bash
  pdflatex presentation.tex
  pdflatex presentation.tex
  ```
  Or from Run1B: `cd analysis/slides && pdflatex presentation.tex && pdflatex presentation.tex`
- **Output:** `presentation.pdf`

## Contents

- Title + event selection
- DIOtail80MixLowTriggerable-KL: calo, then tracker+KL
- NoPrimaryMixLowTriggerable-KL: calo, then tracker+KL
- CE (signal): calo, then tracker+KL
- CE OnSpill: calo, then tracker+KL
- **To do:** Investigate 1650 ns peak; 10% pileup; prefilter primaries on edep; remove fitcon cut
- Summary

Plots are in `analysis/plots/`. Regenerate with `analysis/plot_kl_distributions.py` on the desired ntuple ROOT files.
