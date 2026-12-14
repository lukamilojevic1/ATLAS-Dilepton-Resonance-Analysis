# High-mass Z′ event selection

The files in [historical/](historical/) retain the original ATLAS educational class and file names, including ZBosonAnalysis.C. They are the supplied high-mass adaptations, not copies of the ordinary-Z selection.

| Feature | Ordinary Z selector | Historical high-mass selector |
|---|---|---|
| Mass requirement | Within 25 GeV of 91.18 GeV | At least 150 GeV |
| Jet veto | Zero jets | No veto |
| Mass histogram | 30 bins, 68–114 GeV | 137 bins, 150–7000 GeV |

The high-mass selector and histogram definitions are directly linked above. The main macro includes signal samples at 2, 3, 4 and 5 TeV in both lepton channels. Sample normalization and model identity still require metadata verification.

The historical selector retains a potential out-of-bounds write in the two-element lepton-index array. Do not execute on new events until corrected and tested. The original driver also contains a local input path and PROOF-related legacy options. A separate portable corrected implementation may be introduced after source review; do not rename the historical files or silently alter their behavior.

Original ATLAS attribution and educational-use disclaimer are preserved. See the [upstream license](../../../01-Z-Boson-Reconstruction/code/upstream-reference/LICENSE). The archived text may differ by a terminal newline from the supplied file. No event-level reproduction is claimed.
