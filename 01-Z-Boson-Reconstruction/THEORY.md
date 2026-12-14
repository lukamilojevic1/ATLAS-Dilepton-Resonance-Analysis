# Theoretical foundations — Z boson reconstruction

This chapter connects the physics of neutral-current dilepton production to the educational ATLAS Open Data analysis. Natural units, $\hbar=c=1$, and metric signature $(+,-,-,-)$ are used unless stated otherwise.

## 1. Standard Model and electroweak symmetry

The Standard Model has gauge symmetry $SU(3)_C\times SU(2)_L\times U(1)_Y$. The electroweak sector combines weak isospin and hypercharge. After the Higgs field acquires a vacuum expectation value $v$, the neutral gauge fields mix:

$$
\begin{aligned}
A_\mu &= B_\mu\cos\theta_W+W_\mu^3\sin\theta_W,\\
Z_\mu &= W_\mu^3\cos\theta_W-B_\mu\sin\theta_W.
\end{aligned}
$$

At tree level, with gauge couplings $g,g'$,

$$
\tan\theta_W=\frac{g'}{g},\qquad
M_Z=\frac{v}{2}\sqrt{g^2+g'^2},\qquad
M_W=\frac{gv}{2}.
$$

The photon remains massless; the Z is a massive, electrically neutral spin-1 gauge boson. The tree-level relations are not substitutes for precision electroweak calculations [1].

## 2. Neutral-current interaction

In one conventional overall sign convention, the Z interaction with a fermion field $f$ is

$$
\mathcal L_{Zff}=-\frac{g}{2\cos\theta_W}Z_\mu
\sum_f\bar f\gamma^\mu(g_V^f-g_A^f\gamma^5)f,
$$

$$
g_V^f=T_3^f-2Q_f\sin^2\theta_W,\qquad
g_A^f=T_3^f.
$$

Here $Q_f$ is electric charge in units of the positron charge, and $T_3^f$ denotes the weak isospin of the left-handed fermion. For charged leptons, $T_3=-1/2$ and $Q=-1$. Thus electrons and muons have the same tree-level neutral-current couplings. Different reconstructed spectra may nevertheless arise from detector response, acceptance, radiation and selection.

## 3. Drell–Yan production

At a proton collider, a quark and antiquark can annihilate into a virtual photon or Z, which produces a charged lepton pair [2]:

$$
q\bar q\to \gamma^*/Z\to\ell^+\ell^-,
\qquad \ell=e,\mu.
$$

![Neutral-current Drell–Yan production at leading order](https://media.springernature.com/lw685/springer-static/image/art%3A10.1140%2Fepjc%2Fs10052-022-11133-y/MediaObjects/10052_2022_11133_Fig1_HTML.png)

*Figure reproduced without modification from Ball, R. D., Candido, A., Forte, S. et al., “Parton distributions and new physics searches: the Drell–Yan forward–backward asymmetry as a case study,” Eur. Phys. J. C 82, 1160 (2022), Fig. 1. [DOI: 10.1140/epjc/s10052-022-11133-y](https://doi.org/10.1140/epjc/s10052-022-11133-y). [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). External published illustration, not an original figure of this project.*

Leading-order parton-level topology; not a detector event display. Fermion arrows indicate fermion-number flow.

The neutral-current amplitude is a coherent sum, $\mathcal M=\mathcal M_\gamma+\mathcal M_Z$, so the cross section contains interference. Near the Z resonance the Z contribution is enhanced.

In the leading-order collinear approximation, partons carry proton momentum fractions $x_1,x_2$, giving $\hat s=x_1x_2s=m_{\ell\ell}^2$ before final-state radiation. Therefore the proton collision energy of 13 TeV does not imply a dilepton mass of 13 TeV. Parton distribution functions weight the possible initial states.

## 4. Relativistic kinematics

A particle has four-momentum $p^\mu=(E,p_x,p_y,p_z)$, satisfying

$$
p^2=E^2-|\mathbf p|^2=m^2.
$$

The transverse momentum, azimuthal angle and pseudorapidity are defined by

$$
p_T=\sqrt{p_x^2+p_y^2},\quad
\phi=\mathrm{atan2}(p_y,p_x),\quad
\eta=-\ln\tan(\theta/2).
$$

The polar angle $\theta$ is measured relative to the beam axis. For an ultrarelativistic lepton, neglecting its rest mass,

$$
p^\mu\simeq p_T(\cosh\eta,\cos\phi,\sin\phi,\sinh\eta).
$$

## 5. Derivation of the dilepton invariant mass

Four-momentum conservation motivates reconstructing the parent system from its observed decay products:

$$
m_{\ell\ell}^2=(p_1+p_2)^2
=m_1^2+m_2^2+2(E_1E_2-\mathbf p_1\cdot\mathbf p_2).
$$

Substituting the massless approximation,

$$
\begin{aligned}
m_{\ell\ell}^2 &\simeq 2p_{T1}p_{T2}
[\cosh\eta_1\cosh\eta_2-\sinh\eta_1\sinh\eta_2\\
&\quad-\cos\phi_1\cos\phi_2-\sin\phi_1\sin\phi_2]\\
&=2p_{T1}p_{T2}[\cosh(\eta_1-\eta_2)-\cos(\phi_1-\phi_2)].
\end{aligned}
$$

For example, two massless leptons with $p_T=45\,\mathrm{GeV}$ each, equal pseudorapidities and opposite azimuths give $m_{\ell\ell}=\sqrt{2(45)^2(1+1)}\,\mathrm{GeV}=90\,\mathrm{GeV}$. This is an illustrative calculation, not an observed event.

## 6. Resonance line shape and lifetime

A simplified fixed-width Z propagator has denominator

$$
\hat s-M_Z^2+iM_Z\Gamma_Z.
$$

Its squared magnitude is proportional to

$$
\frac{1}{(\hat s-M_Z^2)^2+M_Z^2\Gamma_Z^2}.
$$

Close to the resonance, $\hat s-M_Z^2=(m-M_Z)(m+M_Z)\simeq 2M_Z(m-M_Z)$, yielding the familiar approximate Lorentzian in mass. The natural width and mean lifetime obey $\tau=\hbar/\Gamma_Z$. Using the historical width input $\Gamma_Z=2.4952\,\mathrm{GeV}$ and $\hbar\simeq6.5821\times10^{-25}\,\mathrm{GeV\,s}$ gives

$$
\tau\simeq2.64\times10^{-25}\,\mathrm{s}.
$$

The mass parameter depends on the line-shape convention. The historical LEP reference used by this project is $91.1876\,\mathrm{GeV}$ [1,2]; it must not be equated automatically with the maximum of a reconstructed histogram or with a fixed-width pole mass.

## 7. Detector response and fit models

A Gaussian can approximate detector smearing but does not model the natural resonance width by itself:

$$
G(x;\sigma)=\frac{1}{\sqrt{2\pi}\sigma}\exp[-x^2/(2\sigma^2)].
$$

The Voigt profile is a convolution of a Lorentzian with a Gaussian [3]:

$$
V(m)=\int_{-\infty}^{\infty}L(m';M,\Gamma)G(m-m';\sigma)\,dm',
\qquad
L(m';M,\Gamma)=\frac{\Gamma/(2\pi)}{(m'-M)^2+(\Gamma/2)^2}.
$$

This is still an approximation: radiation, parton luminosities, interference, selection efficiency and non-Gaussian detector effects can change the observed shape.

A schematic shifted Monte Carlo template model for bin $i$ is

$$
\mu_i(\delta m,a,b)=aS_i(\delta m)+bB_i,
$$

where $S_i$ is a shifted signal prediction, $B_i$ is the background prediction and $a,b$ are normalization factors. A fixed-background fit holds $b$ fixed. This equation describes the conceptual method; the exact implementation and interpolation must be checked against the fit code.

## 8. From theory to the observed distributions

The supplied educational plots are labelled $13\,\mathrm{TeV}$ and approximately $10\,\mathrm{fb}^{-1}$. Black points show data; coloured histograms show simulated contributions. The lower panels display data/prediction ratios.

### Inclusive dilepton spectrum

![Inclusive dilepton invariant mass](figures/hist_mLL.png)

The enhancement around 91 GeV is consistent with the expected Z resonance.

### Electron channel

![Dielectron invariant mass](figures/hist_ee_mLL.png)

### Muon channel

![Dimuon invariant mass](figures/hist_mumu_mLL.png)

Both channels exhibit a peak near 91 GeV. Their agreement with the predictions should be assessed quantitatively, not solely from visual similarity. The plotted distributions are supplied analysis outputs; their exact selection, normalisation and reproducibility remain to be verified.

## 9. Statistical interpretation and limitations

A common goodness-of-fit statistic for approximately Gaussian bin uncertainties is

$$
\chi^2=\sum_i\frac{(n_i-\mu_i)^2}{\sigma_i^2}.
$$

For independent bins and an appropriate model with $k$ freely fitted parameters, the nominal degrees of freedom are $N_{\rm bins}-k$. Correlations or non-Gaussian counting statistics can require different treatments. Small statistical parameter errors do not establish accuracy when model agreement is poor.

The Gaussian, Voigt and template fits are compared in [FITTING.md](FITTING.md). Stability under changes to fit range, background scaling and binning is useful, but is not a complete systematic uncertainty budget. Reconstruction of the Z peak does not by itself validate a high-mass Z-prime search.

## References

1. Particle Data Group, [Z boson mass listing](https://pdgprod.lbl.gov/pdgprod/pdgLive/DataBlock.action?node=S044M) and [Review of Particle Physics](https://pdg.lbl.gov/) (electroweak model and Z-boson line shape).
2. [On electroweak corrections to neutral current Drell–Yan with the POWHEG BOX](https://doi.org/10.1140/epjc/s10052-024-12908-1), European Physical Journal C (2024).
3. CERN ROOT, [TMath namespace documentation](https://root.cern.ch/doc/v638/namespaceTMath.html), Voigt and Breit–Wigner functions.
4. [ATLAS Open Data](https://opendata.atlas.cern/) and [original educational C++ framework](https://github.com/atlas-outreach-data-tools/atlas-outreach-cpp-framework-13tev).
5. [Real particle physics analysis by UK secondary school students using the ATLAS Open Data](https://doi.org/10.1140/epjp/s13360-024-05518-z), European Physical Journal Plus (2024).

Independent educational project; not an official ATLAS measurement.

