# Resonance fitting and stability studies

## 1. Objective and provenance

The objective is to investigate how different descriptions of the reconstructed dilepton mass spectrum affect the fitted Z mass parameter. The figures and numerical outputs are from the supplied educational analysis of ATLAS Open Data at 13 TeV. This chapter documents those outputs, not a new fit performed during documentation. Three original template fit macros and their input histogram backup have now been recovered. See [execution instructions](code/fitting/README.md); the author executed all three macros and the text reports match the originals byte-for-byte (matching Git blob IDs). Gaussian and Voigt original commands remain missing.

All quoted parameter uncertainties below are statistical fit errors only. The historical reference mass used in the supplied template analysis is $91.1876\,\mathrm{GeV}$.

## 2. Gaussian approximation

A simple empirical peak model is

$$
f(m)=A\exp\left[-\frac{(m-\mu)^2}{2\sigma^2}\right].
$$

Here the amplitude, central value and effective width describe the peak phenomenologically. This model does not separately describe natural width, detector smearing, radiative tails or background.

![Preliminary Gaussian fit](figures/fit_Z_preliminarni.png)

The reported result is

$$
\mu=90.564356\pm0.001656\ \mathrm{GeV},
\qquad \sigma=2.896371\pm0.001645\ \mathrm{GeV}.
$$

The reported chi-square is 17732.859 for 5 degrees of freedom, or 3546.572 per degree of freedom. This is extremely poor agreement under the assumed uncertainties. The fitted Gaussian centre must not be interpreted as a precision measurement of the Z mass.

## 3. Breit–Wigner and Voigt models

As derived in [THEORY.md](THEORY.md), a simplified fixed-width resonance near its peak can be represented by a normalized Lorentzian:

$$
L(m;M,\Gamma)=\frac{1}{\pi}\frac{\Gamma/2}{(m-M)^2+(\Gamma/2)^2}.
$$

A Gaussian response is

$$
G(x;\sigma)=\frac{1}{\sqrt{2\pi}\sigma}\exp\left(-\frac{x^2}{2\sigma^2}\right).
$$

Convolving the two gives the Voigt profile:

$$
V(m;M,\Gamma,\sigma)=\int_{-\infty}^{\infty} L(u;M,\Gamma)G(m-u;\sigma)\,du.
$$

In the supplied fit, the natural width was fixed at $\Gamma_Z=2.495200\,\mathrm{GeV}$. The reported detector-smearing parameter is $\sigma=(1.969658\pm0.002321)\,\mathrm{GeV}$. This is an effective fitted parameter, not an independently calibrated detector resolution.

![Voigt fit](figures/fit_Z_voigt.png)

The fitted mass parameter is $m_Z=(91.007940\pm0.003585)\,\mathrm{GeV}$ and the reported reduced chi-square is $\chi^2/\mathrm{ndf}=4526.949/9\simeq502.994$. Although the reported fit statistic is smaller than for the Gaussian fit, the model still describes the data poorly under the assumed uncertainties. The later [Voigt audit](VOIGT_AUDIT.md) reproduced the historical result using an exponentially tilted signal with constant background and bin averaging; the exact original source remains unknown. Radiative effects, acceptance and detector response are possible sources of mismodelling, not causes established by this study.

## 4. Shifted Monte Carlo template

A conceptual binned template model is

$$
\mu_i(\delta m,a,b)=aS_i(\delta m)+bB_i,
$$

where the signal template is shifted by a mass parameter and the background template is scaled by a normalization factor. The reported mass is defined relative to the reference input:

$$
m_Z^{\mathrm{template}}=m_Z^{\mathrm{ref}}+\delta m.
$$

The recovered macros evaluate TH1F::Interpolate at shifted bin centres and call ROOT histogram Fit with RS0 (RQS0 for stability). No bin integration option is specified. See the recovered code for parameter constraints. In particular, the reference mass is an input to this method rather than an independently determined quantity.

![Combined Monte Carlo template fit](figures/fit_Z_template.png)

The supplied output reports a shift of $\delta m=(-0.005341\pm0.001684)\,\mathrm{GeV}$. Adding it to the reference gives

$$
m_Z^{\mathrm{template}}=91.187600-0.005341=91.182259\,\mathrm{GeV}.
$$

The fitted signal and background normalization factors are 0.976166 and 1.500000, respectively. The reported chi-square per degree of freedom is 156.283212/17 = 9.193130. The recovered [combined macro](code/fitting/fit_Z_template.C) sets the background scale bounds to 0.5–1.5, so the reported value reaches the upper bound. The electron-channel fit likewise reaches its upper bound of 5.0.

## 5. Electron and muon channels

![Electron template fit](figures/fit_Z_ee.png)

![Muon template fit](figures/fit_Z_mumu.png)

| Channel | Mass parameter (GeV) | Statistical error (GeV) | χ² / ndf |
| --- | ---: | ---: | ---: |
| Electron pair | 91.169648 | 0.002695 | 255.366560/17 = 15.021562 |
| Muon pair | 91.179221 | 0.002148 | 48.356340/17 = 2.844491 |

![Comparison of electron and muon channels](figures/fit_Z_kanali_poredjenje.png)

The supplied channel comparison reports $\Delta m=(-0.009573\pm0.003447)\,\mathrm{GeV}$ (statistical only). The uncertainty is consistent with adding the two statistical errors in quadrature under an independence assumption:

$$
\sigma_\Delta=\sqrt{\sigma_{ee}^2+\sigma_{\mu\mu}^2}.
$$

The difference is approximately 2.78 times the quoted statistical error. This is not evidence for different physical Z masses or a violation of lepton universality: detector calibration, correlations, modelling uncertainties and fit adequacy have not been fully accounted for.

## 6. Fixed-background fits

The nominal stability analysis fixes the background to its scaled Monte Carlo prediction. In the schematic template model this means holding the background normalization constant.

![Electron fixed-background fit](figures/fit_Z_ee_fixedBG.png)

![Muon fixed-background fit](figures/fit_Z_mumu_fixedBG.png)

| Channel | Mass parameter (GeV) | Statistical error (GeV) | Chi-square / ndf |
| --- | ---: | ---: | ---: |
| Electron pair | 91.167783 | 0.002686 | 325.616401/18 = 18.089800 |
| Muon pair | 91.178390 | 0.002120 | 54.722401/18 = 3.040133 |

The reported fixed-background channel difference is $\Delta m=(-0.010607\pm0.003422)\,\mathrm{GeV}$. This alternative fit is useful as a sensitivity check, not a complete treatment of background uncertainty.

## 7. Stability variations

The supplied study varies the fitted mass range, multiplies the nominal background by 0.7 or 1.3, and combines adjacent bins (rebin factor 2). All reported minimizer statuses are zero; convergence alone does not imply a satisfactory fit.

| Variation | Electron mass (GeV) | Muon mass (GeV) |
| --- | ---: | ---: |
| Nominal 75–107 GeV | 91.167783 | 91.178390 |
| 80–102 GeV | 91.170453 | 91.178034 |
| 82–100 GeV | 91.173413 | 91.177718 |
| Background ×0.7 | 91.167644 | 91.178252 |
| Background ×1.3 | 91.167923 | 91.178528 |
| Rebin ×2 | 91.163246 | 91.177860 |

Define the observed stability envelope as the maximum absolute deviation from the nominal fitted mass over the tested variations:

$$
\Delta_{\mathrm{stab}}=\max_j|m_j-m_{\mathrm{nominal}}|.
$$

The electron envelope is 0.005630 GeV and the muon envelope is 0.000672 GeV, as reported in the supplied results. These are 5.630 and 0.672 MeV, respectively. They summarize only the selected variations; the ±30% background changes are illustrative, not official ATLAS systematic uncertainties.

![Electron fit stability](figures/fit_Z_stabilnost_ee.png)

![Muon fit stability](figures/fit_Z_stabilnost_mumu.png)

## 8. Goodness of fit and interpretation

For independent bins with appropriate approximately Gaussian errors, a conventional statistic is

$$
\chi^2=\sum_i\frac{(n_i-\mu_i)^2}{\sigma_i^2}.
$$

A different objective, such as a binned Poisson likelihood, may be required depending on the data and uncertainty model. The exact statistic used in each fit must be confirmed in the code.

| Reported fit | Mass (GeV) | Statistical error (GeV) | Chi-square / ndf |
| --- | ---: | ---: | ---: |
| Gaussian | 90.564356 | 0.001656 | 3546.572 |
| Voigt | 91.007940 | 0.003585 | 502.994 |
| Combined template | 91.182259 | 0.001684 | 9.193130 |
| Electron template | 91.169648 | 0.002695 | 15.021562 |
| Muon template | 91.179221 | 0.002148 | 2.844491 |
| Electron fixed background | 91.167783 | 0.002686 | 18.089800 |
| Muon fixed background | 91.178390 | 0.002120 | 3.040133 |

The reported muon template fit has the smallest reduced chi-square of these examples, but the fits do not necessarily use identical data, binning or fit ranges. Reduced chi-square alone is not a formal model-selection test across these different samples. None of these results is established as a precision Z mass measurement. The small fit errors must not be confused with total experimental uncertainties.

## 9. Validation status and limitations

The recovered inputs and fit macros are archived, and the histogram-level fits have been rerun. See [VALIDATION.md](VALIDATION.md) and [VOIGT_AUDIT.md](VOIGT_AUDIT.md). Outstanding work includes event-level reproduction, independent ROOT object inspection, sample metadata verification and a complete uncertainty budget. Reconstruction of the known Z resonance is an educational benchmark, not validation of the high-mass search.

## Sources

Numerical values transcribed from supplied analysis logs: fit_Z_preliminarni_rezultat.txt, fit_Z_voigt_rezultat.txt, fit_Z_template_rezultat.txt, fit_Z_kanali_rezultat.txt and fit_Z_stabilnost_rezultat.txt. These logs are archived in [results/](results/README.md).

- [Particle Data Group](https://pdg.lbl.gov/) — particle properties and statistical methods.
- [ROOT fitting manual](https://root.cern/manual/fitting/) — histogram fitting.
- [ATLAS Open Data](https://opendata.atlas.cern/) — educational collision datasets.

Independent educational analysis; not an official ATLAS measurement.

## Analytical fitting revision (v2)

The original Gaussian and Voigt logs and figures remain archived unchanged. New project-specific implementations with documented fit windows, residual diagnostics, covariance reporting and range scans are available in [code/fitting](code/fitting/ANALYTIC_V2.md). Both v2 macros were executed. The additive Voigt v2 is an intermediate hypothesis; the later standalone reconstruction reproduces the historical mass within 0.874 keV. Historical outputs remain distinct from rerun results.
