# Part II — Exploratory Search for High-Mass Dilepton Resonances

## Objective

Investigate high-mass electron and muon pairs in ATLAS Open Data using an exploratory search for a hypothetical neutral resonance $Z^{\prime}$. This is an independent educational study, not a discovery or official ATLAS exclusion.

## Physical motivation

A hypothetical heavy neutral vector boson $Z^{\prime}$ can arise in extensions of the electroweak gauge sector. Its decay to an electron or muon pair motivates a search for a localized distortion of the high-mass dilepton spectrum above the Standard Model continuum. The project investigates this possibility without assuming that any observed excess is a new particle.

$$
q\bar q\to Z^{\prime}\to\ell^+\ell^-.
$$

[Read the theoretical foundations](THEORY.md): gauge extensions, fermion couplings, production, line shape, invariant mass and background.

## Research timeline

| Period | Documented milestone |
|---|---|
| August 2026 | Earlier exploratory high-mass dilepton analysis was underway. The recovered backup of the high-mass histogram files and associated analysis material carries August 2026 timestamps. |
| December 2026 | Historical C++ macros, ROOT histograms, statistical CSV results and original plots were collected and archived on GitHub. Six statistical procedures were rerun, including the fixed-width and multiscale searches, sideband fits, robustness tests, window statistics and simplified counting limits. |

The August records document earlier research activity and the surviving backup, not a verified execution date for every historical statistical result. December records the repository preparation and confirmed numerical reproduction, with nine identical CSV and ten identical PNG output pairs. See [validation](VALIDATION.md).

## Analysis workflow

1. Audit the high-mass event selection and sample normalization separately from Part I.
2. Archive original ROOT histograms, source code and numerical outputs with provenance.
3. Compare observed mass distributions with Standard Model backgrounds and illustrative signal templates.
4. Inspect occupied candidate bins and compute conditional local Poisson probabilities.
5. Study sideband background modeling and robustness.
6. Evaluate fixed-width and multiscale global search statistics using background-only pseudoexperiments.
7. Reproduce simplified counting $CL_s$ limits, with missing signal normalization explicitly flagged.

## Evidence and limitations

The archived historical source files document a fixed-background global diagnostic and a multiscale scan over $500$–$3000\,\mathrm{GeV}$ with widths of $50$, $100$, $150$ and $200\,\mathrm{GeV}$. They explicitly omit per-toy background refitting, full detector/theory systematics and spurious-signal studies. The simplified $CL_s$ routine uses nominal counting expectations and flags incomplete signal samples. These limitations must remain visible.

The historical selection and statistical source files are now archived in [code/selection/historical](code/selection/historical/) and [code/statistics/historical](code/statistics/historical/). Eleven historical CSV outputs, 16 original PNG figures and 38 original ROOT histogram files are archived. Six statistical procedures have been rerun using ROOT 6.40.06; nine CSV and ten PNG output pairs match exactly. Raw-event selection and candidate inspection have not been rerun. Historical conditional excess and counting-limit results are documented in the results chapter; no discovery or official exclusion is claimed. Part I's narrow mass-window selection must not be carried over unchanged.

## Repository organization

- [code/selection](code/selection/README.md) — adapted high-mass selection, retaining original ATLAS class names for provenance
- [code/statistics/historical](code/statistics/historical/) — original statistical macros
- [input-histograms](input-histograms/) — recovered ROOT inputs
- [results](results/) — historical numerical outputs
- [figures](figures/) — historical plots
- [reproduced](reproduced/) — separately generated validation outputs

See [Part I](../01-Z-Boson-Reconstruction/README.md) for the validated ordinary-Z histogram study.

## Detailed analysis documentation

- [Experimental methodology](METHODOLOGY.md)
- [Statistical methods](STATISTICS.md)

- [Historical numerical results](results/README.md)

- [Reproducibility and validation](VALIDATION.md)
- [Scientific discussion and limitations](DISCUSSION.md)
