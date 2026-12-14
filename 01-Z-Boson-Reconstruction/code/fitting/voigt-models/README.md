# Voigt model comparison — completed test cases

This directory organizes the three mathematical hypotheses tested on 14 December 2026. The author ran 18 fits: three models, two bin evaluation conventions, and three nominal initial slopes. The results are archived in [model_comparison.csv](../../../reproduced/voigt-audit/model_comparison.csv). See [scientific audit](../../../VOIGT_AUDIT.md) for the historical comparison.

| Test family | Definition | Conclusion |
|---|---|---|
| A | N V(m) + B exp(k(m-pivot)) | Initial v2 hypothesis; does not reproduce historical fit |
| B | N V(m) exp(k(m-pivot)) + B | Bin-averaged version reproduces historical mass and chi-square closely |
| C | N V(m) + B[1+k(m-pivot)] | Slope reaches lower bound |

All models fix Gamma=2.4952 GeV and pivot=91.1876 GeV. The test range is 80–102 GeV. The actual starting slopes for model C are clipped to ±0.072, although the original CSV labels the requested values ±0.1. All 18 fits returned status 0 and covariance status 3. The lowest chi-square is obtained by B evaluated at bin centres, whereas the bin-averaged B is used specifically for historical reconstruction. Neither describes the data adequately as a precision model.

[Models.h](Models.h) contains the same formulas extracted from the executed audit macro. [Test runner](../fit_Z_voigt_audit.C) retains its original public path to avoid breaking reproduction instructions; its numerical settings and output path are unchanged. The organizational refactor has not yet been rerun. From input-histograms:

```bash
root -l -b -q '../code/fitting/fit_Z_voigt_audit.C'
```

The [standalone historical reconstruction](../fit_Z_voigt_reconstructed.C) is separate from the test suite. No original source recovery is claimed.
