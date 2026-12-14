# Experimental methodology

## 1. Dataset and scope

The supplied ATLAS Open Data plots are labelled with a proton–proton centre-of-mass energy of $\sqrt{s}=13\,\mathrm{TeV}$ and an integrated luminosity of approximately $10\,\mathrm{fb}^{-1}$. The supplied plotting script specifies $\mathcal L=10064\,\mathrm{pb}^{-1}=10.064\,\mathrm{fb}^{-1}$. Whether that exact script generated every archived figure must still be confirmed.

The educational analysis uses reconstructed objects rather than raw detector electronic signals. The objective is to reconstruct the Z resonance in electron and muon pairs and compare observed distributions with simulated predictions.

## 2. Event reconstruction workflow

The intended workflow is:

1. Read the two-lepton ROOT datasets.
2. Apply trigger, identification, isolation and kinematic requirements.
3. Select opposite-sign, same-flavour dilepton candidates.
4. Construct lepton four-momenta and calculate the dilepton invariant mass.
5. Fill histograms for data and simulated samples separately.
6. Normalise simulated contributions and compare with data.
7. Fit the resonance and assess the stability of the fitted parameters.

This is a description of the analysis workflow, not a verified cutflow. The ordinary-Z selector is now archived in [recovered-selection](code/recovered-selection/README.md). Its historical event-level execution is not independently established. The supplied high-mass modification must not be substituted for that snapshot.

## 3. Kinematic observables

The theoretical definitions and derivation are given in [THEORY.md](THEORY.md).

### Transverse momentum

$$
p_T=\sqrt{p_x^2+p_y^2}
$$

![Leading lepton transverse momentum](figures/hist_leadleptpt.png)

![Subleading lepton transverse momentum](figures/hist_subleadleptpt.png)

The leading and subleading distributions have different shapes. Their interpretation as transverse-momentum-ordered objects requires verifying the ordering in the implementation. The visible low-momentum boundary is not sufficient to establish the exact selection threshold.

### Pseudorapidity

$$
\eta=-\ln\tan(\theta/2)
$$

![Leading lepton pseudorapidity](figures/hist_leadlepteta.png)

![Subleading lepton pseudorapidity](figures/hist_subleadlepteta.png)

These distributions describe the angular acceptance of the selected leptons relative to the beam direction. Detector geometry, reconstruction and event selection can all affect their shape.

### Azimuthal angle

$$
\phi=\mathrm{atan2}(p_y,p_x)
$$

![Leading lepton azimuth](figures/hist_leadleptphi.png)

![Subleading lepton azimuth](figures/hist_subleadleptphi.png)

The supplied distributions appear approximately uniform in azimuth. A quantitative uniformity test would require the bin contents and their uncertainties.

## 4. Invariant mass reconstruction

For each dilepton candidate, the reconstructed mass in natural units is

$$
m_{\ell\ell}^2=(E_1+E_2)^2-|\mathbf p_1+\mathbf p_2|^2.
$$

ROOT four-vector classes provide one way of implementing this expression. The actual implementation, input units and event selection must be checked before claiming reproducibility.

The [inclusive spectrum](figures/hist_mLL.png), [electron spectrum](figures/hist_ee_mLL.png) and [muon spectrum](figures/hist_mumu_mLL.png) exhibit the Z resonance region.

## 5. Signal, background and Monte Carlo normalisation

The supplied plot legends identify Z-to-dilepton production as the dominant simulated contribution, alongside diboson, top-pair, single-top and W+jets backgrounds.

For a simulated sample with inclusive cross section and compatible generator-weight convention, a typical event weight is

$$
w_i=\frac{\mathcal L\sigma}{\sum_j w_j^{\mathrm{gen}}}
w_i^{\mathrm{gen}}\prod_k SF_{ik}.
$$

Here the luminosity and cross section must use compatible units. Filter efficiencies, k-factors and other sample-specific corrections must be included when required by the sample metadata; they must not be applied twice. The scale factors correct relevant simulated efficiencies. The exact normalization used for these figures remains to be verified.

For independent weighted simulated events in a bin, the usual statistical variance estimate is

$$
V_{\mathrm{MC}}=\sum_i w_i^2.
$$

It is not generally equal to the weighted bin yield. The uncertainty implementation must be checked in the plotting code.

## 6. Data-to-prediction comparison

The lower panel of each supplied histogram shows a ratio of observed to predicted yield:

$$
R_i=\frac{N_i^{\mathrm{data}}}{N_i^{\mathrm{pred}}}.
$$

Bins with zero predicted yield require special treatment. Ratios close to unity indicate approximate agreement in yield, but are not sufficient to establish a statistically satisfactory model or to validate the high-mass search.

## 7. Resonance fitting and validation

The supplied analysis outputs include Gaussian, Voigt, shifted Monte Carlo template and fixed-background fits. Separate electron and muon channel results and stability variations are archived in [results](results/README.md).

The histogram fits have been rerun and their results and stability tests are documented in [VALIDATION.md](VALIDATION.md). Numerical minimizer convergence alone does not establish model adequacy. Statistical fit errors are not complete measurement uncertainties.

## 8. Reproducibility checklist

- [x] Recover the ordinary Z-region event-selection source code.
- [x] Archive the original upstream revision and applicable license.
- [ ] Document ROOT version, input paths and run commands.
- [ ] Verify sample cross sections, generator sums of weights and luminosity.
- [x] Recover template macros and input histograms; reconstruct missing analytical macros.
- [ ] Investigate plots with no visible entries before interpreting them.
- [x] Rerun histogram fits and compare numerical outputs with archived results.
- [ ] Independently rerun original event selection and regenerate histograms.

No numerical selection thresholds or cutflow counts are asserted here without the corresponding source evidence.

## References

- [ATLAS Open Data](https://opendata.atlas.cern/)
- [Original ATLAS educational C++ framework](https://github.com/atlas-outreach-data-tools/atlas-outreach-cpp-framework-13tev)
- [CERN ROOT documentation](https://root.cern/manual/)
- [Particle Data Group](https://pdg.lbl.gov/)

Independent educational investigation; not an official ATLAS measurement.
