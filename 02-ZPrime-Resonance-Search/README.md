# Part II — Exploratory Search for High-Mass Dilepton Resonances

## Objective

Investigate high-mass electron and muon pairs in ATLAS Open Data using an exploratory search for a hypothetical neutral resonance $Z^{\prime}$. This is an independent educational study, not a discovery or official ATLAS exclusion.

## Analysis workflow

1. Audit the high-mass event selection and sample normalization separately from Part I.
2. Archive original ROOT histograms, source code and numerical outputs with provenance.
3. Compare observed mass distributions with Standard Model backgrounds and illustrative signal templates.
4. Inspect occupied candidate bins and compute conditional local Poisson probabilities.
5. Study sideband background modeling and robustness.
6. Evaluate fixed-width and multiscale global search statistics using background-only pseudoexperiments.
7. Reproduce simplified counting $CL_s$ limits, with missing signal normalization explicitly flagged.

## Evidence and limitations

The supplied historical source snippets document a fixed-background global diagnostic and a multiscale scan over $500$–$3000\,\mathrm{GeV}$ with widths of $50$, $100$, $150$ and $200\,\mathrm{GeV}$. They explicitly omit per-toy background refitting, full detector/theory systematics and spurious-signal studies. The simplified $CL_s$ routine uses nominal counting expectations and flags incomplete signal samples. These limitations must remain visible.

The original files and numerical results have not yet been archived or rerun in this repository. No quantitative excess or exclusion is asserted at this stage. Part I's narrow mass-window selection must not be carried over unchanged.

## Planned repository organization

- code/selection — high-mass selection and upstream comparison
- code/statistics — candidate inspection, background fits, local/global scans, robustness and $CL_s$
- config — sample metadata and normalization
- input-histograms — recovered ROOT inputs
- results — historical numerical outputs
- figures — historical plots
- reproduced — separately generated validation outputs

See [Part I](../01-Z-Boson-Reconstruction/README.md) for the validated ordinary-Z histogram study.
