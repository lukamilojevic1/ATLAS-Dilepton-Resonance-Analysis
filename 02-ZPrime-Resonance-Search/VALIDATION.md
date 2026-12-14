# Reproducibility and validation

## Archived inputs and environment

The author recovered 38 original ROOT histogram files from the backup of the high-mass analysis, and archived them with [SHA-256 checksums](input-histograms/SHA256SUMS.txt). The author confirmed that the dielectron data histogram has 137 bins spanning 150–7000 GeV. The reruns used CERN ROOT 6.40.06 in Ubuntu under WSL.

Original [figures](figures/) and [CSV outputs](results/) remain separate from the [reproduced outputs](reproduced/). The histogram archive was committed in 822037f and the rerun outputs in [91855e7](https://github.com/lukamilojevic1/ATLAS-Dilepton-Resonance-Analysis/commit/91855e7aedc8c2e43bd2b6fb2caf02cccd86caa6).

## Reproduction commands

Run from the Part II directory, with ROOT on PATH. These commands write to a separate output directory and do not overwrite historical outputs.

~~~bash
mkdir -p reproduced/{global,multiscale,sideband,robustness,cls}

root -l -b -q 'code/statistics/historical/ZPrimeGlobalBumpHunt.C(500000,526447,"input-histograms/data.root","reproduced/global")'
root -l -b -q 'code/statistics/historical/ZPrimeMultiscaleBumpHunt.C(500000,526448,"input-histograms/data.root","reproduced/multiscale")'
root -l -b -q 'code/statistics/historical/ZPrimeDielectronSidebandFit.C("input-histograms/data.root","reproduced/sideband")'
root -l -b -q 'code/statistics/historical/ZPrimeRobustnessTest.C("input-histograms/data.root","reproduced/robustness")'
root -l -b -q 'code/statistics/historical/ZPrimeWindowStats.C("input-histograms","reproduced/cls")'
root -l -b -q 'code/statistics/historical/ZPrimeBumpAndCLs.C("input-histograms","reproduced/cls")'
~~~

WindowStats must precede BumpAndCLs, using the same output directory. An initial CLs attempt without the intermediate CSV produced invalid empty limits; the dependency was then satisfied and all affected outputs regenerated.

## Exact comparison

The author compared the nine reproduced CSVs against historical files with cmp. All nine were byte-identical. A subsequent remote Git tree audit independently confirmed matching blob IDs for all nine CSV pairs and all ten reproduced PNG pairs at commit 91855e7.

| Procedure | CSV matches | PNG matches |
|---|---:|---:|
| Global bump hunt | 2/2 | 2/2 |
| Multiscale bump hunt | 2/2 | 2/2 |
| Sideband fit | 1/1 | 2/2 |
| Robustness test | 2/2 | 2/2 |
| Window statistics | 1/1 | — |
| Simplified CLs | 1/1 | 2/2 |
| Total | 9/9 | 10/10 |

To repeat the byte comparison from this directory:

~~~bash
for f in reproduced/*/*.csv; do
    cmp -s "$f" "results/$(basename "$f")" &&
        echo "IDENTICAL: $f" || echo "DIFFERENT OR MISSING: $f"
done
for f in reproduced/*/*.png; do
    cmp -s "$f" "figures/$(basename "$f")" &&
        echo "IDENTICAL: $f" || echo "DIFFERENT OR MISSING: $f"
done
~~~

## Reproduced diagnostics

- Fixed-width scan: 2496 of 500000 toys exceed the observed statistic; global probability 0.004992.
- Multiscale scan: 5873 of 500000 toys exceed the observed statistic; global probability 0.011746.
- Robustness: 72 of 72 configurations returned valid fits.
- Sideband: fit statuses 0, 0, 1 for three, four and five parameters. The unsuccessful five-parameter fit is reproduced, not validated as a sound model.
- Simplified CLs: the 5 TeV combined signal remains unavailable because the historical muon sumWeights is missing.

## Scope of validation

This is exact histogram-level reproduction using the same source, inputs and random seeds; it is not independent experimental confirmation. The candidate event inspection, candidate-bin report, original raw-event selection, remaining historical plots, and full sample-metadata audit were not rerun as part of these six procedures. Input checksums support integrity, not correctness of the selection. A complete nuisance-parameter treatment, background bias assessment and full search calibration remain outstanding. See [discussion](DISCUSSION.md).
