# Recovered template fit macros

The three macros in this directory were recovered from the author's backup. Only input configuration/output paths and related status messages were changed for portability. The mathematical models and fit settings are unchanged. Original copies are retained in the author's backup.

## Run with ROOT 6.40

From the Z reconstruction directory, with the recovered input-histograms directory now present:

```bash
mkdir -p reproduced
cd input-histograms
root -l -b -q '../code/fitting/fit_Z_template.C'
root -l -b -q '../code/fitting/fit_Z_channels.C'
root -l -b -q '../code/fitting/fit_Z_stability.C'
```

Run separately. The macros read the sample ROOT files from the working directory, the configuration from ../config/Files_base.txt, and write to ../reproduced/ rather than overwriting archived results.

The template macros evaluate interpolated bin contents at bin centres, using ROOT histogram Fit with RS0 or RQS0. Combined signal includes $Z\to e^+e^-$, $Z\to\mu^+\mu^-$ and $Z\to\tau^+\tau^-$; individual channels use only the matching direct decay as signal. The integrated luminosity is $\mathcal L=10064\,\mathrm{pb}^{-1}$. The combined background scale reached its upper bound of 1.5; the electron-channel background scale reached its upper bound of 5. These constraints and the poor goodness of fit limit interpretation. The displayed prediction errors are not a full uncertainty model for the fit. Numerical convergence alone is insufficient. The original Gaussian and Voigt commands are still missing.

Executed by the author; the three text reports match the archived originals byte-for-byte. See [validation](../../VALIDATION.md).

## Reconstructed analytical fits (v2)

See [Gaussian and Voigt methodological revision](ANALYTIC_V2.md) for the new implementations, execution instructions and limitations.

## Voigt test cases and final reconstruction

See [voigt-models](voigt-models/README.md). From input-histograms, run `root -l -b -q '../code/fitting/fit_Z_voigt_reconstructed.C'` to reproduce the final bin-averaged model. The standalone output is archived in [reproduced](../../reproduced/voigt-reconstructed/).
