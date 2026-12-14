# Experimental methodology — high-mass dilepton search

## Event selection

The [historical selector](code/selection/historical/ZBosonAnalysis.C) is an adaptation of the ATLAS educational framework, not a new detector reconstruction. It accepts electron or muon triggers and requires tight lepton identification.

| Selection | Requirement in source |
|---|---|
| Transverse momentum | $p_T>25\,\mathrm{GeV}$ |
| Track and calorimeter relative isolation | Each below 0.15 |
| Electron acceptance | $\lvert\eta\rvert<2.47$, excluding $1.37\leq\lvert\eta\rvert\leq1.52$ |
| Muon acceptance | $\lvert\eta\rvert<2.5$ |
| Transverse impact parameter significance | Below 5 for electrons, 3 for muons (as implemented) |
| Longitudinal impact parameter | $\lvert z_0\sin\theta\rvert<0.5$ (input length convention) |
| Multiplicity | Exactly two accepted leptons |
| Charge and flavour | Opposite charge, same flavour |
| Invariant mass | $m_{\ell\ell}\geq150\,\mathrm{GeV}$ |
| Jet veto | None |

Four-vectors are constructed with the input momenta and energies, and their summed invariant mass is converted from MeV to GeV. See [histogram definitions](code/selection/historical/ZBosonAnalysisHistograms.h): 137 bins over 150–7000 GeV, each 50 GeV wide.

The selection contains an inherited two-element array write before the multiplicity check; it must be corrected and tested before a new event-level run. Input lepton ordering and trigger matching also require review. No verified cutflow is available yet.

## Simulation and normalization

The selector multiplies the MC generator weight by electron, muon, trigger and pileup scale factors; single-top samples use the sign of the generator weight. Data weight is one. The [window statistics macro](code/statistics/historical/ZPrimeWindowStats.C) scales each MC histogram using

$$
H_i^{\mathrm{scaled}}=\frac{\mathcal L\sigma}{\sum_j w_j}H_i^{\mathrm{raw}},
\qquad \mathcal L=10064\,\mathrm{pb}^{-1}.
$$

This describes the implemented formula, not independent validation of the cross sections, weight sums, filter efficiencies or single-top convention. Missing or incompatible metadata must be resolved before interpreting signal limits. The historical 5 TeV muon signal has zero sumWeights in the macro and is not physically normalized.

## Analysis sequence

1. Produce channel-separated mass histograms and inspect candidate bins.
2. Use local signal-template FWHM windows for nominal MC counting.
3. Fit smooth dielectron sideband models excluding 2350–2400 GeV.
4. Scan 500–3000 GeV at one and multiple window widths.
5. Test robustness to sideband model and range choices.
6. Calculate simplified combined counting CLs where both signal yields exist.

See [statistical methods](STATISTICS.md). Six histogram-level procedures were reproduced from the archived inputs. See [validation](VALIDATION.md). Raw-event selection and event-level candidate inspection remain outstanding, as does a complete normalization audit.
