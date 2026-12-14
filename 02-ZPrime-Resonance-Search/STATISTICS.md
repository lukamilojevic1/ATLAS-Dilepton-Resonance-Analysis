# Statistical methods — high-mass dilepton search

## 1. Local counting probability

For observed integer count $n$ and fixed positive background expectation $b$,

$$
p_{\mathrm{local}}=P(N\geq n\mid b)
=\sum_{j=n}^{\infty}\frac{e^{-b}b^j}{j!}.
$$

The one-sided Gaussian equivalent is $Z=\Phi^{-1}(1-p_{\mathrm{local}})$; the window-statistics macro clips values with $p\geq0.5$ to zero. The local count does not incorporate background uncertainty or the look-elsewhere effect. For illustration only, two events at a hypothetical fixed background of 0.02 give $p=1-e^{-0.02}(1+0.02)\simeq1.9735\times10^{-4}$. This is not a recovered result.

## 2. Smooth sideband models

The [dielectron sideband macro](code/statistics/historical/ZPrimeDielectronSidebandFit.C) defines $x=m/\sqrt{s}$, with $\sqrt{s}=13000\,\mathrm{GeV}$, and three nested empirical forms:

$$
f_3(m)=e^{a_0}(1-x)^{a_1}x^{a_2},
$$

$$
f_4(m)=e^{a_0}(1-x)^{a_1}x^{a_2+a_3\ln x},
$$

$$
f_5(m)=e^{a_0}(1-x)^{a_1}x^{a_2+a_3\ln x+a_4(\ln x)^2}.
$$

The code clamps the logarithm of the prediction to [-700,700] before exponentiation. It fits over 500–3000 GeV with the candidate bin 2350–2400 GeV excluded (ROOT options SLRQ0; likelihood, range and fit result). It evaluates the fit at bin centres, then estimates the candidate count via

$$
b=\frac{1}{50\,\mathrm{GeV}}\int_{2350\,\mathrm{GeV}}^{2400\,\mathrm{GeV}} f(m)\,dm.
$$

This centre-fit/integral-prediction convention must be retained for historical reproduction and tested separately for consistency. The four-parameter model supplies the nominal estimate; model spread and covariance-based integral error are diagnostics, not a full uncertainty model.

## 3. Global search

The [fixed-width scan](code/statistics/historical/ZPrimeGlobalBumpHunt.C) tests 50 bins of width 50 GeV over 500–3000 GeV. The [multiscale scan](code/statistics/historical/ZPrimeMultiscaleBumpHunt.C) uses widths of 1, 2, 3 and 4 base bins. The number of windows is

$$
N_{\mathrm{windows}}=50+49+48+47=194.
$$

For each window, counts and expectations are summed. The search statistic is the smallest local probability (equivalently its negative base-ten logarithm). Pseudoexperiments draw independent Poisson counts in base bins from the fixed four-parameter fitted background. Overlapping windows share those toy counts, retaining their correlations. The empirical global probability is

$$
\widehat p_{\mathrm{global}}=\frac{N_{\mathrm{exceed}}}{N_{\mathrm{toys}}},
$$

where exceedances have a minimum local probability no larger than the observed one (up to the numerical tolerance in code). Both macros default to 500000 toys, with seeds 526447 and 526448 respectively; Wilson 95% intervals quantify toy sampling uncertainty. The approximation $1-(1-p)^2$ assumes two independent channels with equal global probabilities; it is not a joint channel likelihood.

**Limitations:** the same candidate-excluded fit is fixed for all toys. No per-toy refit, selection of the excluded window, background-shape uncertainty or detector/theory systematics are propagated. Therefore the result is a conditional diagnostic, not a fully calibrated discovery significance. A data-driven candidate choice must be accounted for in a future full search calibration.

## 4. Robustness study

The [robustness macro](code/statistics/historical/ZPrimeRobustnessTest.C) varies the background order (3 or 4 parameters), lower fit edge (400, 500, 600 GeV), upper edge (2800, 3000, 3200 GeV) and four excluded/test windows (2350–2400, 2300–2400, 2350–2450, 2300–2450 GeV). Thus

$$
2\times3\times3\times4=72
$$

configurations are attempted. Fit status and validity are checked before computing the expected count and local probability. This is sensitivity testing, not 72 independent discoveries or a complete systematic error estimate.

## 5. Signal windows and simplified limits

The [window-statistics macro](code/statistics/historical/ZPrimeWindowStats.C) climbs from the generated mass bin to an adjacent local signal maximum and extends the window while neighboring bins remain at least half the maximum. It reports the signal fraction, scaled signal and background counts and conditional local probability. Its Asimov expected significance for positive background is

$$
Z_A=\sqrt{2[(s+b)\ln(1+s/b)-s]}.
$$

The zero-background branch in the historical code uses a separate fallback and should not be interpreted as the limit of this formula.

The [CLs macro](code/statistics/historical/ZPrimeBumpAndCLs.C) sums electron and muon counts within their respective signal windows and uses the simplified lower-tail ratio

$$
CL_s(\mu)=\frac{P(N\leq n\mid b+\mu s)}{P(N\leq n\mid b)}.
$$

It bisects to find the observed upper signal strength at $CL_s=0.05$. No nuisance parameters or full shape likelihood enter this calculation. The 5 TeV combined result is unavailable because the muon normalization is missing. Any benchmark exclusion is conditional on the nominal sample assumptions.

## Validation status

All mathematical definitions above were inspected in the archived C++ source. Six histogram-level procedures have been reproduced, with exact matches for nine CSVs and ten PNGs. See [validation](VALIDATION.md), [historical results](results/README.md) and [discussion](DISCUSSION.md). These conditional diagnostics do not establish a discovery or official exclusion.
