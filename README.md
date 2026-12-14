# ATLAS Dilepton Resonance Analysis

*From Standard Model Z boson reconstruction to exploratory searches for high-mass Z′ resonances.*

**Author:** Luka Milojević

**Field:** Experimental Particle Physics

**Project type:** Independent educational research project

---

## 1. Introduction

This project explores experimental particle physics through the analysis of publicly available ATLAS Open Data.

The central objective is to investigate dilepton invariant mass distributions, beginning with the reconstruction of the well-established Standard Model Z boson and subsequently extending the analysis to exploratory searches for hypothetical high-mass Z′ resonances.

## 2. Research Objectives

- Reconstruct the Z boson using dilepton collision events.
- Investigate invariant mass distributions.
- Study electron and muon final states.
- Extend the analysis to the high-mass region.
- Explore potential deviations from the expected background.
- Investigate local and global statistical significance.
- Evaluate the limitations and robustness of the analysis.

## 3. Project Structure

### [Part I — Standard Model Z Boson Reconstruction](01-Z-Boson-Reconstruction/README.md)

- Theoretical background
- Event selection
- Invariant mass reconstruction
- Histograms and statistical fitting
- Results and physical interpretation

### [Part II — Exploratory Z′ Resonance Search](02-ZPrime-Resonance-Search/README.md)

- Physics beyond the Standard Model
- High-mass dilepton event selection
- Background modelling
- Resonance search methods
- Local and global significance
- Robustness tests and limitations

## 4. Computational Tools

- CERN ROOT
- C++
- Python
- ATLAS Open Data

## 5. Scientific Integrity

This project is an independent educational investigation based on publicly available ATLAS data and adapted analysis software. AI-assisted programming and documentation are used as supporting tools.

Preliminary statistical deviations are not interpreted as evidence of a new particle without independent validation and a comprehensive treatment of uncertainties.

This project is not an official ATLAS Collaboration analysis.

## 6. References

- [ATLAS Open Data](https://opendata.atlas.cern/)
- [CERN ROOT](https://root.cern/)
- [Original ATLAS C++ analysis framework](https://github.com/atlas-outreach-data-tools/atlas-outreach-cpp-framework-13tev)

## 7. Research timeline

| Period | Documented milestone |
|---|---|
| July 2026 | Early written draft on Z boson reconstruction using ATLAS Open Data. |
| August 2026 | High-mass dilepton exploration; surviving backup of high-mass histograms and analysis material carries August timestamps. |
| December 2026 | Consolidation of historical analysis materials, GitHub archival, documentation and histogram-level numerical reproduction of both studies. |

The timeline distinguishes the development of the research from its later archival in this repository. July is supported by a dated manuscript draft; August by earlier analysis records and backup timestamps. The precise dates of individual historical fits and statistical runs are not established by these records. See the timelines in [Part I](01-Z-Boson-Reconstruction/README.md#research-timeline) and [Part II](02-ZPrime-Resonance-Search/README.md#research-timeline).

## 8. Project Status

Part I: histogram-level numerical reproduction completed, including the 18-case Voigt audit and standalone reconstruction. Event-level reproduction and a complete uncertainty budget remain outstanding. Part II: original high-mass histograms, code, figures and numerical outputs archived. Six histogram-level statistical procedures reproduced; all nine CSV and ten PNG pairs match exactly. See [validation](02-ZPrime-Resonance-Search/VALIDATION.md) and [scientific discussion](02-ZPrime-Resonance-Search/DISCUSSION.md). Raw-event reproduction and a complete systematic uncertainty treatment remain outstanding.
