# Voigt model audit — 14 December 2026

The recovered histogram was fitted using three five-parameter models over 80–102 GeV, each with bin-centre and bin-averaged evaluation and three starting slopes. All 18 runs returned status 0, valid flag 1 and covariance status 3. The author installed GSL 2.8 after ROOT reported a missing GSL integrator. The results below are transcribed from the author's terminal output, not an independently executed fit.

| Model | Bin average | Representative mass (GeV) | Chi-square | NDF |
|---|---|---:|---:|---:|
| Additive exponential | No | 90.5748622358 | 9304.05674911 | 9 |
| Additive exponential | Yes | 90.5748706959 | 9319.29492342 | 9 |
| Tilted signal + constant background | No | 91.019205215 | 4508.79490272 | 9 |
| Tilted signal + constant background | Yes | 91.0079391261 | 4526.94866741 | 9 |
| Linear background | No | 90.5831957404 | 7991.51649907 | 9 |
| Linear background | Yes | 90.5832262336 | 8004.21764798 | 9 |

Representative rows use starting slope zero, not selection by mass. The linear model reaches its slope bound of $-0.08\,\mathrm{GeV}^{-1}$. The tilted model with bin-centre evaluation has the smallest chi-square among the tested models; the bin-averaged variant is of particular interest for historical reproducibility, not because it minimizes chi-square across all variants.

## Historical reproduction

The bin-averaged tilted model is

$$
f(m)=N\,V(m-m_Z;\sigma,\Gamma_Z)\exp[k(m-m_0)]+B,
$$

$$
m_0=91.1876\,\mathrm{GeV},\qquad
\Gamma_Z=2.4952\,\mathrm{GeV}.
$$

ROOT option `I` evaluates the bin-average of the function rather than only its centre:

$$
\mu_i=\frac{1}{\Delta m_i}\int_{m_i^-}^{m_i^+} f(m)\,dm.
$$

| Parameter | Historical | Bin-averaged tilted model |
|---|---:|---:|
| Mass (GeV) | 91.007940 | 91.0079391261 |
| Fit error (GeV) | 0.003585 | 0.00358588762294 |
| Sigma (GeV) | 1.969658 | 1.96965681597 |
| Slope (GeV⁻¹) | −0.057115 | −0.0571146686075 |
| Background | 16146.7 | 16146.6599292 |
| Normalization (counts · GeV) | 6655490 | 6587540.51294 |
| Chi-square | 4526.949 | 4526.94866741 |

The mass difference is $-0.8739\,\mathrm{keV}$. The normalization differs by about 1.02% relative to the archived rounded value; a different exponential pivot can absorb a normalization factor, but the original pivot and formula are not known. Agreement in the other parameters and objective is strong evidence for a numerically equivalent reconstruction, not proof of identical source code. The three starting slopes yield masses spanning approximately 3.079 keV for this variant.

The reduced chi-square remains approximately 503, so this model is not an adequate precision description of the observed spectrum. Statistical errors are conditional on the model and exclude systematic uncertainty. No official ATLAS measurement is claimed.

Code: [diagnostic macro](code/fitting/fit_Z_voigt_audit.C). Historical source: [Voigt report](results/fit_Z_voigt_rezultat.txt). The original v2 outputs remain unchanged. The full [audit CSV](reproduced/voigt-audit/model_comparison.csv) is archived and verified present. The standalone [reconstruction macro](code/fitting/fit_Z_voigt_reconstructed.C) was executed by the author and returned $m_Z=(91.0079391261\pm0.00358588762294)\,\mathrm{GeV}$, $\chi^2=4526.94866741$, $\mathrm{ndf}=9$ and status 0, identical to the representative audit row at printed precision. PNG creation was confirmed by terminal output; all four standalone artifacts are now archived in [voigt-reconstructed](reproduced/voigt-reconstructed/), and the text report confirms the quoted numerical values.
