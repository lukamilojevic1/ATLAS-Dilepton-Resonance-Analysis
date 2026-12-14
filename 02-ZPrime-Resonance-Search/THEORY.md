# Theoretical foundations — high-mass dilepton resonances

## 1. Motivation: physics beyond the Standard Model

The Standard Model describes the known electroweak neutral current through the photon and the Z boson. Extensions of its gauge symmetry can introduce an additional electrically neutral spin-1 boson, conventionally called $Z^{\prime}$. For example, an additional Abelian gauge factor gives

$$
SU(3)_C\times SU(2)_L\times U(1)_Y\times U(1)_X.
$$

The additional symmetry may be spontaneously broken, generating a heavy neutral gauge boson. Its mass and couplings depend on the particular theory. The Sequential Standard Model (SSM) is a phenomenological benchmark with Z-like fermion couplings, not a complete ultraviolet theory. The exact generator benchmark of the recovered signal samples must be verified before assigning them a model-specific interpretation [1,2].

## 2. Interaction with fermions

A generic neutral vector interaction can be parameterized as

$$
\mathcal L_{\mathrm{int}}=-g_X Z^{\prime}_\mu\sum_f
\bar f\gamma^\mu(c_V^f-c_A^f\gamma^5)f.
$$

Here $g_X$ is a coupling strength and $c_V^f,c_A^f$ are model-dependent vector and axial couplings. In a simplified single-scalar Abelian breaking model, with scalar charge $q_X$ and vacuum expectation value $v_X/\sqrt{2}$, the kinetic term gives $M_{Z^{\prime}}=|g_Xq_X|v_X$ if mixing is neglected.

## 3. Production at a proton collider

The relevant leading-order process is

$$
q\bar q\to Z^{\prime}\to\ell^+\ell^-,
\qquad \ell=e,\mu.
$$

The Standard Model continuum has the same final state through $\gamma^*/Z$. In general the amplitudes add coherently:

$$
\mathcal M=\mathcal M_\gamma+\mathcal M_Z+\mathcal M_{Z^{\prime}}.
$$

Interference may alter the observed shape. A separate positive signal template does not automatically account for it.

In the collinear leading-order approximation $\hat s=x_1x_2s$. For an illustrative resonance of mass $2.4\,\mathrm{TeV}$ at $\sqrt{s}=13\,\mathrm{TeV}$,

$$
x_1x_2=\frac{(2.4)^2}{13^2}\simeq0.0341.
$$

For equal parton momentum fractions, $x_1=x_2\simeq0.185$. This is a kinematic example, not an observed event or measured resonance. Parton distribution functions weight the initial states and affect the production rate.

## 4. Resonance and reconstructed invariant mass

A simplified constant-width propagator contributes a factor

$$
\frac{1}{(\hat s-M^2)^2+M^2\Gamma^2}
$$

to the squared amplitude. The natural width $\Gamma$ depends on the allowed decay channels and their couplings. The reconstructed mass also depends on detector response, radiation and acceptance. A narrow intrinsic resonance need not produce a narrow reconstructed peak.

From the observed lepton four-vectors,

$$
m_{\ell\ell}^2=(p_1+p_2)^2
\simeq 2p_{T1}p_{T2}
[\cosh(\eta_1-\eta_2)-\cos(\phi_1-\phi_2)].
$$

The derivation is given in [Part I theory](../01-Z-Boson-Reconstruction/THEORY.md).

## 5. Background and expected counts

Neutral-current Drell–Yan production is an irreducible background. Other processes may also produce selected dileptons. An illustrative expected signal count is

$$
N_s=\mathcal L\,\sigma(pp\to Z^{\prime})
\,\mathcal B(Z^{\prime}\to\ell^+\ell^-)\,A\epsilon.
$$

Here $A$ and $\epsilon$ denote acceptance and efficiency. The actual template weights and generator conventions must be audited rather than inferred from this schematic formula.

## 6. Connection to the implemented search

The historical selector requires $m_{\ell\ell}\geq150\,\mathrm{GeV}$ and does not impose the ordinary-Z jet veto. The mass histogram spans $150$–$7000\,\mathrm{GeV}$ with 137 bins of width $50\,\mathrm{GeV}$. The statistical scan covers $500$–$3000\,\mathrm{GeV}$. These are implementation choices confirmed in the archived source, not evidence of a particle.

A local excess must be evaluated against the background model and the number of tested regions. The historical global diagnostics use fixed fitted background expectations, with no per-toy refit or full systematic treatment. A conditional statistical excess alone cannot establish a new boson.

## References

1. P. Langacker, [The Physics of Heavy Z′ Gauge Bosons](https://arxiv.org/abs/0801.1345), Rev. Mod. Phys. 81, 1199 (2009).
2. ATLAS Collaboration, [Search for new high-mass phenomena in the dilepton final state](https://arxiv.org/abs/1707.02424), JHEP 10 (2017) 182.
3. ATLAS Collaboration, [Search for high-mass dilepton resonances using 139 inverse femtobarns](https://arxiv.org/abs/1903.06248), Phys. Lett. B 796 (2019), 68–87. This official study is external context, not the dataset or result of this educational project.
4. [ATLAS Open Data](https://opendata.atlas.cern/).

Independent educational investigation; no discovery or official exclusion claimed.
