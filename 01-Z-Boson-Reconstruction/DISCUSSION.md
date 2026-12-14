# Scientific discussion

The reconstructed dilepton mass spectrum provides an educational demonstration of the Z resonance in ATLAS Open Data. At leading order the neutral-current Drell–Yan process is quark-antiquark annihilation through a virtual photon or Z boson, followed by a same-flavour opposite-charge lepton pair. The invariant mass is reconstructed from the lepton four-momenta. See [theory](THEORY.md) and [methodology](METHODOLOGY.md).

## Model dependence
A Gaussian is a local phenomenological approximation; it does not represent the full resonance line shape. A Voigt profile combines a Lorentzian natural width with Gaussian smearing, but the reconstructed spectrum can also reflect photon radiation, $\gamma^*/Z$ interference, parton luminosities, detector response, selection and backgrounds. These are plausible contributions, not individually measured causes of the residuals in this study. The analytical v2 fits exhibit poor goodness of fit and range sensitivity far exceeding their conditional statistical errors.

The recovered MC templates give substantially smaller residual discrepancies in the nominal fits, although fitting windows and parameter counts differ and raw chi-square values are not a formal comparison of models. In particular, the electron channel shows a larger reduced chi-square and range sensitivity than the muon channel. No detector-specific cause can be established without further calibration studies. Bound saturation in the combined and $e^+e^-$ fits is an additional warning.

## What is established
The historical combined, channel and stability reports were reproduced byte-for-byte from the recovered histogram inputs. The reconstructed Gaussian implementation matches the historical numerical fit very closely. The initial additive Voigt implementation differs from the historical result. The subsequent 18-case audit identified a bin-averaged tilted-signal model that reproduces the historical mass within 0.874 keV and reproduces the chi-square to reported precision. The standalone macro returned the same mass and chi-square as the zero-slope-start audit row. See [Voigt audit](VOIGT_AUDIT.md). This distinction is essential: software reproducibility does not imply model adequacy.

## Limitations and next steps
The template mass is defined relative to an assumed reference mass. The fit errors are statistical and conditional on the model, and do not include a complete treatment of calibration, resolution, Monte Carlo statistical uncertainty, correlations, selection or theory systematics. The original event-level workflow has not been rerun. The Voigt discrepancy was investigated through the documented model comparison. The historical formula is not known exactly, and its reconstructed equivalent remains a poor physical fit (reduced chi-square approximately 503).

This educational study supports a transition to high-mass dilepton searches, but the ordinary-Z selection and its mass window must not be reused unchanged in that search. No evidence of new physics is claimed here.

See [numerical validation](VALIDATION.md) for quantitative results.
