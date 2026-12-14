# Source code audit and reproducibility status

## Upstream reference

The [pinned ATLAS reference source](upstream-reference/README.md) is archived separately with its original license and attribution. Its event selector uses a mass window within 25 GeV of 91.18 GeV in the selected flavour channel and requires zero jets. The upstream invariant-mass histogram has 30 bins spanning 68–114 GeV. These facts are confirmed directly from [the source](upstream-reference/ZBosonAnalysis.C) and [histogram definitions](upstream-reference/ZBosonAnalysisHistograms.h). They describe the upstream implementation, not necessarily the exact historical run that generated the archived results.

## Scope separation

The submitted high-mass selector variants belong to [Part II](../../02-ZPrime-Resonance-Search/README.md), not to this ordinary-Z study. The recovered ordinary-Z selector is archived separately below.

## Technical issues identified during static inspection

- The submitted selector and upstream reference use a fixed array of length two for selected lepton indices, writing before checking the final multiplicity. An event containing more than two accepted leptons can write outside the array. A future corrected version should use a vector or bounded writes while preserving the final exactly-two condition.
- The two leptons are assigned in input order; verify whether the input is $p_T$ ordered before calling them leading and subleading.
- Submitted compatibility changes disable PROOF and use a machine-specific input directory. Portable run instructions should replace local absolute paths with configurable inputs.
- Some histogram definitions have no visible entries in the supplied plots. The cause needs to be established from the fill logic and original ROOT outputs.
- Original Gaussian and Voigt fit commands have not been recovered. The three template macros have now been recovered and archived in [fitting/](fitting/README.md), with portable paths.

## Reproduction status

The original numerical fit logs and ROOT outputs are available in [results](../results/README.md). The ordinary Z selector and all 30 input ROOT files were recovered in the author's ZIP backup; the selector and histogram inputs are now archived in [recovered-selection](recovered-selection/README.md) and [input-histograms](../input-histograms/README.md). The recovered selector has a Z mass window and zero-jet requirement. Its historical execution has not been independently established. The author executed the histogram-level fits in ROOT; independent event-level execution and ROOT object inspection remain outstanding. Preserve the historical outputs; any reconstructed or corrected code must be separately identified, tested and compared against them.

Do not present the upstream snapshot as the author's own code or as a verified reproduction of the results.

The missing exploratory Gaussian and Voigt implementations have been reconstructed as new v2 code; see [methodological revision](fitting/ANALYTIC_V2.md). They are not historical originals. Both v2 macros were executed by the author, followed by the [Voigt audit](../VOIGT_AUDIT.md) and standalone reconstruction.
