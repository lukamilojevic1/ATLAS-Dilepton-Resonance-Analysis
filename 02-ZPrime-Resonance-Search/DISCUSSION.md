# Scientific discussion and limitations

## 1. What was observed

Two historical dielectron event records have reconstructed masses of 2352.505058 and 2387.504237 GeV, within a 2350–2400 GeV bin. These values are documented in [candidate records](results/ZPrime_candidate_events.csv); the event-level reconstruction was not repeated. The fixed-width scan reproduces the count of two events in this bin.

For the nominal global-scan background of 0.0218166087998 events, the conditional Poisson tail for two or more events is

$$
p_{\mathrm{local}}=1-e^{-b}(1+b)=0.00023454905368,
$$

corresponding to approximately 3.498 standard deviations under the one-sided normal convention. A small simulated background count (including an empty MC bin) does not establish an absence of physical background.

## 2. Local versus global inference

| Diagnostic | Conditional p-value | Approximate one-sided Z |
|---|---:|---:|
| Local nominal global-scan bin | 0.000234549 | 3.498 |
| Fixed-width dielectron scan | 0.004992 | 2.576 |
| Multiscale dielectron scan | 0.011746 | 2.266 |

Source: [historical results](results/README.md) and [exact reproduction](VALIDATION.md). The Gaussian equivalents use the inverse survival function of a standard normal distribution. The broader scan includes additional correlated opportunities for upward fluctuations. The two global p-values are conditional on the fitted background used to generate toys. They do not account for repeating the fitting procedure or candidate selection in each toy. The approximate two-channel correction is not a calibrated combined-channel test.

![Reproduced multiscale toy statistic](reproduced/multiscale/ZPrime_multiscale_toys.png)

## 3. Background-model limitations

The robustness study yields a local significance range of approximately 2.700–3.685 standard deviations over 72 valid configurations. This is a sensitivity envelope, not a confidence interval or a full systematic uncertainty.

The four-parameter sideband fit reports 0.02250360014 expected events, while the global and robustness fits report 0.0218166087998. Both outputs were exactly reproduced; their difference is therefore not a failure to recover the original numerical outputs. Different fit initialization procedures exist in the source, but the quantitative cause of the difference has not been isolated. The sideband covariance-based uncertainty of 0.02050679829 is comparable to its nominal background. The five-parameter fit has nonzero status and must not be presented as an equally reliable model.

![Historical background robustness](figures/ZPrime_robustness_background.png)

## 4. Interpretation of simplified limits

The nominal combined counting calculation returns observed upper signal strengths of 0.0545466, 0.603342 and 6.1428 for the 2, 3 and 4 TeV templates. The 5 TeV value is unavailable. These values depend on the archived MC normalization and signal-window definitions; no complete uncertainty model or official benchmark exclusion follows from them. Missing signal metadata must be recovered from verified sample records rather than estimated.

## 5. Future scientific improvements

A stronger analysis would correct and test the event-selection array bounds, reproduce the raw-event cutflow and candidate records, audit cross sections and weight sums, validate the background fit and its covariance, perform a spurious-signal study, and calibrate the complete search procedure with background refits and the same candidate-selection rule in pseudoexperiments. A simultaneous electron/muon likelihood with justified nuisance parameters would be preferable to an approximate two-channel correction. Independent data would be needed for confirmation of any excess.

## Conclusion

The project demonstrates exact reproduction of six histogram-level statistical procedures, including one million background-only pseudoexperiments across two scans. It illustrates the distinction between local fluctuation probabilities and conditional global probabilities, and documents both successful and unsuccessful fits. The evidence is insufficient to establish a new resonance or an official exclusion. This is independent educational research using ATLAS Open Data.
