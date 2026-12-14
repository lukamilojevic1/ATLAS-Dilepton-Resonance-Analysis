# Source code audit and reproducibility status

## Upstream reference

The [pinned ATLAS reference source](upstream-reference/README.md) is archived separately with its original license and attribution. Its event selector uses a mass window within 25 GeV of 91.18 GeV in the selected flavour channel and requires zero jets. The upstream invariant-mass histogram has 30 bins spanning 68–114 GeV. These facts are confirmed directly from [the source](upstream-reference/ZBosonAnalysis.C) and [histogram definitions](upstream-reference/ZBosonAnalysisHistograms.h). They describe the upstream implementation, not necessarily the exact historical run that generated the archived results.

## Submitted source versions

Both submitted ZBosonAnalysis.C versions instead require reconstructed dilepton mass >= 150 GeV and remove the jet veto. Both corresponding histogram headers define 137 bins from 150 to 7000 GeV (50 GeV per bin). They therefore belong to the high-mass Z-prime study, not the ordinary Z mass reconstruction. The two selector versions differ by closing braces near the end of Process; neither was compiled here.

The submitted high-mass selector requires electron or muon trigger, tight identification, lepton pT > 25 GeV, two relative isolation quantities below 0.15, flavour-specific acceptance and impact-parameter criteria, exactly two selected leptons, opposite charge and same flavour. These thresholds are source observations, not confirmation of the ordinary Z selection.

## Technical issues identified during static inspection

- The submitted selector and upstream reference use a fixed array of length two for selected lepton indices, writing before checking the final multiplicity. An event containing more than two accepted leptons can write outside the array. A future corrected version should use a vector or bounded writes while preserving the final exactly-two condition.
- The two leptons are assigned in input order; verify whether the input is pT ordered before calling them leading and subleading.
- Submitted compatibility changes disable PROOF and use a machine-specific input directory. Portable run instructions should replace local absolute paths with configurable inputs.
- Some histogram definitions have no visible entries in the supplied plots. The cause needs to be established from the fill logic and original ROOT outputs.
- Original Gaussian and Voigt fit commands have not been recovered. The three template macros have now been recovered and archived in [fitting/](fitting/README.md), with portable paths.

## Reproduction status

The original numerical fit logs and ROOT outputs are available in [results](../results/README.md). The ordinary Z selector and all 30 input ROOT files were recovered in the author's ZIP backup; the selector and histogram inputs are now archived in [recovered-selection](recovered-selection/README.md) and [input-histograms](../input-histograms/README.md). The recovered selector has a Z mass window and zero-jet requirement. Its historical execution has not been independently established. The current environment has neither ROOT nor uproot available, so no compilation or ROOT object inspection has been performed. Preserve the historical outputs; any reconstructed or corrected code must be separately identified, tested and compared against them.

Do not present the upstream snapshot as the author's own code or as a verified reproduction of the results.

The missing exploratory Gaussian and Voigt implementations have been reconstructed as new v2 code; see [methodological revision](fitting/ANALYTIC_V2.md). They are not historical originals and have not been executed here.
