# Historical numerical results

The eleven CSV files in this directory were recovered from the author's supplied files and archived without changing their numerical contents. They are historical outputs, not a new ROOT execution.

## Dielectron candidate

[Candidate bins](ZPrime_candidate_bins.csv) and [candidate event records](ZPrime_candidate_events.csv) identify two events in the interval 2350–2400 GeV, with reconstructed masses 2352.505058 and 2387.504237 GeV. These are two separate event records, not a fitted resonance mass. The nominal MC estimate in that bin is zero, so the original candidate-bin report correctly marks its local probability NA; zero simulated entries do not establish zero physical background.

## Sideband and robustness

The [sideband report](ZPrime_ee_sideband_fit.csv) gives the following predictions for this bin:

| Model | Expected count | Fit status |
|---|---:|---:|
| Three parameters | 0.02090064449 | 0 |
| Four parameters | 0.02250360014 | 0 |
| Five parameters | 0.02250427286 | 1 |

The five-parameter fit did not return status zero; its value must not be treated as an equally validated alternative. The four-parameter sideband report gives local p = 0.000249439177 and covariance-based count error 0.02050679829. The separately executed global and robustness macros give a nominal background of 0.0218166087998 and local p = 0.00023454905368. The discrepancy between these nominal predictions is retained and must be investigated by a reproducibility audit, rather than silently replacing one with the other.

The [robustness summary](ZPrime_robustness_summary.csv) reports 72/72 valid fits. Expected counts span 0.0152076055068–0.0857212911678 and conditional local significance spans 2.699642–3.684736 standard deviations. The [individual scenarios](ZPrime_robustness_scenarios.csv) preserve all configurations. This is sensitivity to selected analysis choices, not a complete uncertainty budget.

## Fixed-width global search

| Quantity | Historical result |
|---|---:|
| Search range (GeV) | 500–3000 |
| Number of bins | 50 |
| Most discrepant bin (GeV) | 2350–2400 |
| Observed count | 2 |
| Expected count | 0.0218166087998 |
| Minimum local p | 0.00023454905368 |
| Toys | 500000 |
| Exceedances | 2496 |
| Global dielectron p | 0.004992 |
| Wilson 95% interval | [0.00480041669961, 0.00519118945335] |
| Approximate two-channel p | 0.009959079936 |

$$
\widehat p_{\mathrm{global}}=\frac{2496}{500000}=0.004992.
$$

Source: [global result](ZPrime_global_result.csv) and [50-bin scan](ZPrime_global_scan.csv).

## Multiscale global search

The recovered [multiscale summary](ZPrime_multiscale_result.csv) and [194-window scan](ZPrime_multiscale_scan.csv) identify the same 50 GeV candidate window. The historical run records 5873 exceedances in 500000 toys (seed 526448), giving $p_{\mathrm{global}}=5873/500000=0.011746$, with Wilson 95% interval [0.0114510926254, 0.0120484097475]. The approximate two-channel probability is 0.023354031484. The global calculation is conditional on a fixed candidate-excluded background and is not a fully calibrated discovery test.

## Simplified combined counting CLs

| Benchmark mass (GeV) | Data | Nominal SM | Signal | Observed upper signal strength |
|---|---:|---:|---:|---:|
| 2000 | 1 | 3.1886 | 66.3357 | 0.0545466 |
| 3000 | 0 | 0.0339777 | 4.96523 | 0.603342 |
| 4000 | 0 | 0.0049217 | 0.487682 | 6.1428 |
| 5000 | 0 | 0.0049217 | NA | NA |

Source: [CLs limits](ZPrime_CLs95_limits.csv) and [channel FWHM statistics](ZPrime_window_statistics.csv). The historical nominal counting model flags 2 and 3 TeV benchmarks below unit signal strength, but these are educational conditional limits, not official exclusions. The 5 TeV result lacks muon normalization. No full systematic model is included.

## Outstanding checks

Original ROOT histograms and figures are now archived. Six procedures were rerun, with nine CSVs and ten PNGs exactly matching the historical files. The two candidate CSVs and remaining historical plots were not independently reproduced. See [validation](../VALIDATION.md) and [discussion](../DISCUSSION.md). Event-level reconstruction and full systematic uncertainties remain outstanding. See [statistical methods](../STATISTICS.md).
