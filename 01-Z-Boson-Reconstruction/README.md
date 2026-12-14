# Part I — Z Boson Reconstruction

## Research objective

Reconstruct the Standard Model Z resonance in electron and muon pairs using ATLAS Open Data from proton–proton collisions at a centre-of-mass energy of 13 TeV.

## Physics and analysis scope

- Electroweak neutral-current interactions and dilepton final states.
- Relativistic four-momentum and invariant mass reconstruction.
- Lepton kinematics, event selection and comparison with Monte Carlo predictions.
- Gaussian, Voigt and Monte Carlo template fits.
- Electron–muon channel comparison and fit stability tests.

## Repository contents

- [Theoretical foundations](THEORY.md): electroweak physics, Drell–Yan production, relativistic kinematics and resonance line shapes.
- [Experimental methodology](METHODOLOGY.md): reconstruction workflow, kinematic distributions, normalization and validation checklist.
- [Resonance fitting and stability studies](FITTING.md): Gaussian, Voigt and Monte Carlo template results, channel comparisons and limitations.
- [Original numerical results](results/README.md): five text logs and five ROOT files.
- [Source code audit](code/README.md): pinned upstream reference, submitted source classification and outstanding reproducibility issues.
- [Figures](figures/): inclusive, electron and muon invariant-mass distributions; leading and subleading lepton transverse momentum, pseudorapidity and azimuth.

- [Numerical validation](VALIDATION.md): historical versus rerun results.
- [Scientific discussion](DISCUSSION.md): interpretation and limitations.
- [Reproduced outputs](reproduced/): 24 files from the executed histogram fits.

## Status and limitations

Recovered histogram inputs and fitting code are archived. The author reproduced the MC-template numerical reports and closely reproduced the Gaussian fit; the reconstructed Voigt model differs from the historical result. Event-level reproduction remains unverified. Quoted fit uncertainties are statistical only; the stability tests do not constitute a complete systematic uncertainty evaluation. Fit quality must be assessed before interpreting mass estimates.

This is an independent educational investigation, not an official ATLAS measurement.

## Sources

- [ATLAS Open Data](https://opendata.atlas.cern/)
- [Original ATLAS C++ analysis framework](https://github.com/atlas-outreach-data-tools/atlas-outreach-cpp-framework-13tev)
- [CERN ROOT](https://root.cern/)
