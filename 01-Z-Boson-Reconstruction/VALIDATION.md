# Numerical validation — 14 December 2026

## Scope and evidence
I ran the five ROOT macros on the recovered input histograms using Ubuntu 26.04 (x86_64). After execution, I inspected the execution logs and the contents of ZBoson_Validation.tar.gz. The archive contains 24 files: 10 PNG images (readability verified), 7 ROOT files (magic headers verified), 5 TXT reports and 2 CSV scans. ROOT object internals were not independently inspected. This validation reproduces the analysis from archived histograms rather than independently rerunning the event selection from the original ntuples.

The three template reports (confirmed by matching Git blob IDs) are byte-for-byte identical to their historical counterparts in [results](results/README.md), including the 12 stability configurations. The new analytical macros completed with status 0, valid fit flag 1 and covariance status 3 for all six range choices. PNG export initially failed because libjpeg.so.8 and libtiff.so.6 were missing; installing libjpeg-turbo8 and libtiff6 resolved the observed export failure.

## Nominal comparison

| Fit | Historical mass (GeV) | Rerun mass (GeV) | Rerun fit error (GeV) | Rerun χ² / ndf |
|---|---:|---:|---:|---:|
| Gaussian | 90.564356 | 90.564353 | 0.001656 | 17732.859 / 5 |
| Voigt | 91.007940 | 90.574866 | 0.001764 | 9304.057 / 9 |
| Combined MC template | 91.182259 | 91.182259 | 0.001684 | 156.283212 / 17 |
| $e^+e^-$ | 91.169648 | 91.169648 | 0.002695 | 255.366560 / 17 |
| $\mu^+\mu^-$ | 91.179221 | 91.179221 | 0.002148 | 48.356340 / 17 |
| $e^+e^-$ fixed background | 91.167783 | 91.167783 | 0.002686 | 325.616401 / 18 |
| $\mu^+\mu^-$ fixed background | 91.178390 | 91.178390 | 0.002120 | 54.722401 / 18 |

The Gaussian mass differs by $-2.8714\,\mathrm{keV}$, computed from the unrounded rerun mass minus the archived mass. Its objective and width agree to reported precision. The initial additive Voigt v2 mass differed by $-433.074\,\mathrm{MeV}$; its historical chi-square was 4526.949/9. The later audit resolved the numerical discrepancy (see below).

## Sensitivity to fit range

| Model | Window (GeV) | Mass (GeV) | χ² / ndf |
|---|---|---:|---:|
| Gaussian | 85–97 | 90.564353 | 17732.859 / 5 |
| Gaussian | 83–99 | 90.508282 | 53819.418 / 7 |
| Gaussian | 86–96 | 90.629422 | 2504.571 / 3 |
| Voigt | 80–102 | 90.574866 | 9304.057 / 9 |
| Voigt | 78–104 | 90.548913 | 14005.226 / 11 |
| Voigt | 82–100 | 90.610499 | 5079.626 / 7 |

Maximal absolute shifts from nominal: 65.069 MeV (Gaussian) and 35.634 MeV (Voigt). The tested Voigt windows do not explain the 433 MeV historical discrepancy. The original background formula and exact signal implementation are unknown. Do not tune to the archived mass. Reported p-values of zero reflect numerical underflow, not a literal zero probability.

## Template stability and interpretation
The fixed-background stability envelopes are 5.630 MeV (ee) and 0.672 MeV (mumu), as reproduced in the original report. These are maximum shifts under the specified illustrative range, background and rebinning variations, not a complete systematic uncertainty. The combined background normalization reaches 1.5 and the electron channel reaches 5, their upper bounds. The template approach uses a nominal mass of 91.1876 GeV as an input reference, so these are relative template shifts, not independent precision measurements. All nominal fits have reduced chi-square above unity; the Gaussian and Voigt are particularly inadequate.

## Reproduction instructions
See [template macros](code/fitting/README.md) and [analytical v2](code/fitting/ANALYTIC_V2.md). Preserve historical outputs. The rerun archive was inspected locally; the 24 generated outputs are now archived in [reproduced/](reproduced/) in commit 0766ca8. No new official ATLAS measurement or discovery is claimed.

## Voigt diagnostic follow-up
The archived Voigt report records a slope and background amplitude but not their mathematical placement. A new [diagnostic macro](code/fitting/fit_Z_voigt_audit.C) compares additive exponential background, exponentially tilted signal with constant background, and linear background, with bin-centre and bin-averaged predictions and three starting slopes. All use the same nominal 80–102 GeV range and fixed natural width. These are hypotheses, not recovered historical definitions. The author executed all 18 fits successfully after installing GSL 2.8. Results are summarized in [VOIGT_AUDIT.md](VOIGT_AUDIT.md). The tilted-signal model with bin averaging reproduces the historical mass, sigma, slope, background and chi-square to numerical or reported precision, although the original exact formula and normalization convention are not established. The additive model v2 is preserved as a documented intermediate result.

## Final standalone Voigt reconstruction

The author executed the standalone macro and all four output files are now archived in [reproduced/voigt-reconstructed](reproduced/voigt-reconstructed/). The [report](reproduced/voigt-reconstructed/fit_Z_voigt_reconstructed.txt) confirms $m_Z=(91.0079391261\pm0.00358588762294)\,\mathrm{GeV}$, $\chi^2=4526.94866741$, $\mathrm{ndf}=9$, status 0 and covariance status 3. The difference from the historical mass is $-0.8739\,\mathrm{keV}$. Reduced chi-square remains about 503. The original source and full uncertainty treatment are not established.
