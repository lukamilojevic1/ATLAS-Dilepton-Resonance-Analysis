# Part I — Z Boson Reconstruction

## Research objective

Reconstruct the Standard Model Z resonance in electron and muon pairs using ATLAS Open Data from proton–proton collisions at a centre-of-mass energy of 13 TeV.

## Physics and analysis scope

- Electroweak neutral-current interactions and dilepton final states.
- Relativistic four-momentum and invariant mass reconstruction.
- Lepton kinematics, event selection and comparison with Monte Carlo predictions.
- Gaussian, Voigt and Monte Carlo template fits.
- Electron–muon channel comparison and fit stability tests.

## Research timeline

| Period | Documented milestone |
|---|---|
| July 2026 | An early manuscript draft on Z boson reconstruction using ATLAS Open Data was prepared. This establishes early work on the subject, not the completion date of the fits. |
| December 2026 | Historical ROOT histograms, C++ macros, plots and fit results were consolidated and archived on GitHub. Histogram-level fit reproduction, channel stability checks and the Voigt-model audit were documented. |

The historical outputs predate their GitHub archival; individual original fit dates are not assigned where supporting records are unavailable. The December commits record the portfolio preparation and numerical validation.

## Repository contents

- [Theoretical foundations](THEORY.md): electroweak physics, Drell–Yan production, relativistic kinematics and resonance line shapes.
- [Experimental methodology](METHODOLOGY.md): reconstruction workflow, kinematic distributions, normalization and validation checklist.
- [Resonance fitting and stability studies](FITTING.md): Gaussian, Voigt and Monte Carlo template results, channel comparisons and limitations.
- [Original numerical results](results/README.md): five text logs and five ROOT files.
- [Source code audit](code/README.md): pinned upstream reference, submitted source classification and outstanding reproducibility issues.
- [Figures](figures/): inclusive, electron and muon invariant-mass distributions; leading and subleading lepton transverse momentum, pseudorapidity and azimuth.

- [Numerical validation](VALIDATION.md): historical versus rerun results.
- [Scientific discussion](DISCUSSION.md): interpretation and limitations.
- [Reproduced outputs](reproduced/): 29 fit artifacts: 24 initial rerun outputs, one Voigt audit CSV and four standalone reconstruction outputs.

- [Voigt model comparison](VOIGT_AUDIT.md): completed 18-case diagnostic study.
- [Voigt test cases](code/fitting/voigt-models/): mathematical definitions and test instructions.
- [Published Feynman diagram](THEORY.md#3-drellyan-production): leading-order neutral-current production, reproduced from Ball et al. (2022), CC BY 4.0.

## Status and limitations

Recovered histogram inputs and fitting code are archived. The author reproduced the MC-template numerical reports and closely reproduced the Gaussian fit; the original additive Voigt reconstruction differed, but the subsequent tilted-signal bin-averaged reconstruction reproduces the historical numerical result closely. Event-level reproduction remains unverified. Quoted fit uncertainties are statistical only; the stability tests do not constitute a complete systematic uncertainty evaluation. Fit quality must be assessed before interpreting mass estimates.

This is an independent educational investigation, not an official ATLAS measurement.

## Sources

- [ATLAS Open Data](https://opendata.atlas.cern/)
- [Original ATLAS C++ analysis framework](https://github.com/atlas-outreach-data-tools/atlas-outreach-cpp-framework-13tev)
- [CERN ROOT](https://root.cern/)
