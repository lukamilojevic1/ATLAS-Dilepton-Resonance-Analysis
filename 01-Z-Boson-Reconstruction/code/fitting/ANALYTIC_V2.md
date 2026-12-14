# Gaussian and Voigt fitting — methodological revision (v2)

The exploratory Gaussian and Voigt analyses produced archived figures and numerical logs, but their complete original executable commands were not retained. The new implementation is a reconstruction written specifically for this repository, not an exact restoration or a claim that the historical results have been reproduced. Its purpose is to improve reproducibility, portability, diagnostics and auditability. The original outputs remain unchanged.

## Models and assumptions

Both routines read `hist_mLL` from the recovered `data.root` (30 uniform bins spanning $68$–$114\,\mathrm{GeV}$). They minimize $\chi^2$ using the stored data errors and evaluate the model at bin centres (ROOT option `RSQN0`). Bins with zero error are excluded. No Monte Carlo (MC) subtraction is performed.

The Gaussian is a signal-only local approximation:

$$
f_G(m)=N\,G(m-m_Z;\sigma).
$$

Here $G$ is the normalized Gaussian density and $\sigma$ is its effective width.

The additive Voigt v2 model is

$$
f_V(m)=N\,V(m-m_Z;\sigma,\Gamma_Z)+B\exp\left[k(m-m_0)\right],
$$

$$
m_0=91.1876\,\mathrm{GeV},\qquad
\Gamma_Z=2.4952\,\mathrm{GeV}.
$$

Here $V$ denotes `TMath::Voigt`, $B$ is the background count at the pivot $m_0$, and $k$ has units $\mathrm{GeV}^{-1}$. The fixed Lorentzian full width $\Gamma_Z$ is taken from the archived Voigt log. The effective Gaussian smearing parameter $\sigma$ is not an independently calibrated detector resolution. The normalization $N$ has units of counts times $\mathrm{GeV}$; dividing by the bin width $\Delta m$ gives the corresponding integrated signal yield in this bin-centre convention.

The original historical formula is not known exactly. The additive v2 model above is distinct from the later [bin-averaged tilted-signal reconstruction](../../VOIGT_AUDIT.md).

The nominal fit windows (Gaussian $85$–$97\,\mathrm{GeV}$, Voigt $80$–$102\,\mathrm{GeV}$) and two alternative windows for each are new choices, motivated by a local peak approximation versus a broader line-shape study. They are not inferred exact historical windows. See `ZAnalyticFitV2.h` for initial parameters, parameter bounds, and all intervals. Changing ranges and model assumptions can change the fitted mass.

## Execution

Run from 01-Z-Boson-Reconstruction in a ROOT 6.40 environment:

```bash
cd input-histograms
root -l -b -q '../code/fitting/fit_Z_gaussian_v2.C'
root -l -b -q '../code/fitting/fit_Z_voigt_v2.C'
```

The routines create ../reproduced/analytic-v2 and write separate TXT reports, CSV range scans, PNG plots with standardized residuals and ROOT objects containing data, sampled model, fit result and covariance. Re-running overwrites v2 outputs only, not historical results. A valid minimizer status alone is not enough: inspect covariance quality, boundary flags, chi-square, degrees of freedom, p-value, and range sensitivity. Statistical fit errors exclude systematic uncertainty and should not be interpreted as precision mass measurements. The residuals use data errors only and are not independent test statistics after fitting.

## Historical comparison

| Model | Archived mass (GeV) | Archived fit error (GeV) | Archived chi-square / ndf |
|---|---:|---:|---:|
| Gaussian | 90.564356 | 0.001656 | 17732.859 / 5 |
| Voigt | 91.007940 | 0.003585 | 4526.949 / 9 |

Sources: [Gaussian log](../../results/fit_Z_preliminarni_rezultat.txt), [Voigt log](../../results/fit_Z_voigt_rezultat.txt). Both historical fits have poor goodness of fit. The v2 reports calculate the mass difference against these archived values; agreement is not required or guaranteed. Do not substitute new results for old ones.

**Validation status:** both v2 macros were executed; see [validation](../../VALIDATION.md). The additive Voigt v2 remains an archived intermediate model. The later [Voigt audit](../../VOIGT_AUDIT.md) and standalone reconstruction establish close historical numerical agreement.
