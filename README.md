# Diffractive instanton signal for a PPS-tagged selection (CMS 2017H low pileup, 13 TeV)

This repository simulates the single-diffractive production of a QCD instanton,

```math
p\,p \;\to\; p' \;+\; [\text{rapidity gap}] \;+\; X, \qquad X = \mathbb{P}\text{ remnant} + I + \text{proton remnant},
```

in the region where the intact proton $`p'`$ is measured by the CMS Precision Proton Spectrometer (PPS), i.e. at a fractional
proton energy loss $`\xi`$ of a few $`10^{-2}`$ to about $`0.2`$. Section 2 introduces the physics model, its variables, parameters and
assumptions; Section 3 lists every free parameter; Sections 4-7 give the code and the commands, step by step.

> **No parameter value in this document is a recommendation.** Every physics and analysis choice is listed in the
> [parameter card](#3-parameter-card-free-parameters) and has to be set explicitly by the user. The column "feasibility study"
> only records what was used in the exploratory study of November 2026, for reproducibility.

---

## Contents

1. [Scope and status](#1-scope-and-status)
2. [Physics model](#2-physics-model)
3. [Parameter card (free parameters)](#3-parameter-card-free-parameters)
4. [Repository layout](#4-repository-layout)
5. [Prerequisites and build](#5-prerequisites-and-build)
6. [Step-by-step simulation](#6-step-by-step-simulation)
7. [Model variations](#7-model-variations)
8. [Known limitations and open items](#8-known-limitations-and-open-items)
9. [Site-specific paths to edit](#9-site-specific-paths-to-edit)
10. [References](#10-references)

---

## 1. Scope and status

| Part | Status |
|---|---|
| Parton-level generator (`InstantonGenSD`): Pomeron flux $`\times`$ Pomeron gluon density $`\times`$ proton gluon density $`\times`$ instanton cross section, LHE output | implemented |
| Hadronisation with Pythia 8.312, including multiparton interactions (MPI) in the Pomeron-proton system | implemented ($`\pi^+`$ stand-in, Sec. 2.8) |
| Particle-level observables for the PPS region | implemented (`had_pps.py`) |
| Full CMS detector simulation (UL 2017 low-PU conditions) | implemented (HepMC $`\to`$ GEN-SIM $`\to`$ DIGI+PU $`\to`$ RECO $`\to`$ MiniAOD $`\to`$ ntuple) |
| **Intact proton in the event record** | **not implemented**: $`\xi`$, $`\lvert t\rvert`$ and the proton side are stored as truth only |
| **PPS simulation** | **not implemented**: the PPS tag is applied at analysis level with an acceptance shape measured in data (Step 5) |
| Reggeon (sub-leading) exchange | not in the generator; available as an exact per-event reweighting (Step 7) |

---

## 2. Physics model

### 2.1 Process and kinematic variables

```
 proton A (+z) ───────────────────────────────────►  p'  (intact; E' = (1-ξ) E_beam, p_T ≈ √|t|)   → PPS
                 ╲  ℙ  (colour-singlet exchange: carries the fraction ξ of the proton momentum, momentum transfer t)
                  ╲ g  (carries the fraction β of the Pomeron momentum)
                   ╲════ I  (instanton, mass M)  ──►  n_g gluons + one q_R q̄_L pair per flavour
                  ╱ g  (carries the fraction x₂ of proton B)
 proton B (-z) ───────────────────────────────────►  proton remnant
 
 pseudorapidity:  +y_beam ── [ empty: rapidity gap ] ── η_edge ── ℙ remnant ── I ── proton remnant ── -y_beam
```

| Symbol | Definition |
|---|---|
| $`s`$ | squared pp centre-of-mass energy ($`\sqrt{s} = 13`$ TeV); $`E_\text{beam} = \sqrt{s}/2`$ |
| $`y_\text{beam}`$ | beam rapidity, $`y_\text{beam} = \ln(\sqrt{s}/m_p) = 9.54`$ at 13 TeV |
| $`\xi \equiv x_{\mathbb{P}}`$ | fractional energy loss of the intact proton, $`\xi = 1 - E'/E_\text{beam}`$; equal to the fraction of the proton momentum carried by the Pomeron |
| $`t`$ | squared four-momentum transfer at the proton vertex, $`t = (p - p')^2 \lt 0`$; kinematic limit $`\lvert t\rvert_\text{min} = m_p^2\,\xi^2/(1-\xi)`$; the proton transverse momentum is $`p_T' \simeq \sqrt{\lvert t\rvert}`$ |
| $`M_X`$ | mass of everything except $`p'`$: $`M_X^2 \simeq \xi\, s`$ |
| $`\eta_\text{edge}`$ | edge of the rapidity gap on the intact-proton side: $`\lvert\eta_\text{edge}\rvert \simeq y_\text{beam} - \ln(1/\xi)`$ (e.g. $`2.6`$ for $`\xi = 10^{-3}`$, $`7.2`$ for $`\xi = 0.1`$; outside HF, $`\lvert\eta\rvert \gt 5.2`$, for $`\xi \gtrsim 0.013`$) |
| $`\beta`$ | momentum fraction of the Pomeron carried by the gluon entering the instanton (H1 call this variable $`z`$); its fraction of the proton momentum is $`\beta\xi`$ |
| $`x_2`$ | momentum fraction of proton B carried by the other gluon |
| $`M`$ | instanton mass, $`M^2 = \hat s = \beta\,\xi\,x_2\, s`$ |
| $`\tau`$ | $`\tau = M^2/(\xi s) = \beta\, x_2`$ (the gluon-gluon luminosity is an integral over $`\beta \in [\tau, 1]`$) |
| $`y_I`$ | instanton rapidity, $`y_I = \tfrac12 \ln(\beta\xi/x_2)`$ (positive towards the intact proton) |
| $`\mu`$ | factorisation scale at which the parton densities are evaluated |

### 2.2 Diffractive factorisation and the signal cross section

Diffractive factorisation writes the parton density of a proton that stays intact as a **flux** of colour-singlet exchanges
times their **parton densities** (H1 2006, Eq. 15):

```math
f_i^{D}(\xi, t, \beta, \mu^2) \;=\; f_{\mathbb{P}/p}(\xi, t)\; f_{i/\mathbb{P}}(\beta, \mu^2) \;+\; n_{\mathbb{R}}\; f_{\mathbb{R}/p}(\xi, t)\; f_{i/\mathbb{R}}(\beta, \mu^2),
```

with a leading Pomeron ($`\mathbb{P}`$, Sec. 2.3-2.4) and a sub-leading Reggeon ($`\mathbb{R}`$, Sec. 2.5) term. In pp collisions,
additional soft interactions between the two protons destroy the gap (and the intact proton) in most events; this is the
gap-survival factor $`S^2`$ (Sec. 2.6). For $`gg \to I`$ with the Pomeron term only, the cross section is

```math
\sigma \;=\; S^2 \int d\xi \int dt\; f_{\mathbb{P}/p}(\xi, t) \int d\beta\; g_{\mathbb{P}}(\beta, \mu^2) \int dx_2\; g_p(x_2, \mu^2)\;\; \hat\sigma_{gg\to I}\!\left(\hat s = \beta\,\xi\,x_2\,s\right),
```

where $`g_{\mathbb{P}}`$ is the gluon density of the Pomeron (Sec. 2.4), $`g_p`$ the gluon density of the proton and
$`\hat\sigma_{gg\to I}`$ the instanton cross section (Sec. 2.7). Changing variables to $`M`$ and $`\ln\beta`$, the generator computes
for one slice $`[\xi_\text{lo}, \xi_\text{hi}]`$ and one proton side

```math
\sigma_\text{slice} \;=\; S^2\; \Phi_\text{slice} \int_{M_\text{min}}^{M_\text{max}} dM\; \hat\sigma(M)\; \frac{2}{M} \int_{\ln\tau}^{0} d\ln\beta\;\; \big[\beta\, g_{\mathbb{P}}(\beta,\mu^2)\big]\, \big[x_2\, g_p(x_2,\mu^2)\big], \qquad x_2 = \tau/\beta,\quad \tau = \frac{M^2}{\xi_i\, s},
```

```math
\Phi_\text{slice} \;=\; \int_{\xi_\text{lo}}^{\xi_\text{hi}} d\xi \int_{-1\,\text{GeV}^2}^{-\lvert t\rvert_\text{min}} dt\; f_{\mathbb{P}/p}(\xi, t),
```

where $`\Phi_\text{slice}`$ (the flux integrated over the slice) is computed exactly and $`\xi_i`$ is one representative value of
$`\xi`$ per slice, which fixes the Pomeron beam energy $`\xi_i E_\text{beam}`$ in the LHE file. Events are generated with $`M`$
distributed as $`\hat\sigma(M)`$ and $`\ln\beta`$ uniform, and unweighted with the integrand. With `orient=both` the two proton sides
are generated in separate files and `sigma(slice)` in the log is their sum.

<p align="center"><img src="docs/figures/signal_xsec_xi.png" width="520"><br>
<em>Fig. 1. Generated cross section per unit ln ξ, both proton sides, S² = 0.1, H1 Fit B, μ = 1/ρ, Pomeron term only, in four mass
bins (feasibility study; data in <code>docs/data/sigma_slices.csv</code>). The shaded band is the 2017 PPS acceptance.</em></p>

### 2.3 Pomeron flux $`f_{\mathbb{P}/p}(\xi, t)`$

The flux is the probability density for the proton to emit a Pomeron with $`(\xi, t)`$ and stay intact. H1 use a Regge form
(H1 2006, Eq. 14):

```math
f_{\mathbb{P}/p}(\xi, t) \;=\; A_{\mathbb{P}}\; \frac{e^{B_{\mathbb{P}}\, t}}{\xi^{\,2\alpha_{\mathbb{P}}(t) - 1}}, \qquad \alpha_{\mathbb{P}}(t) = \alpha_{\mathbb{P}}(0) + \alpha'_{\mathbb{P}}\, t,
```

which is equivalent to

```math
f_{\mathbb{P}/p}(\xi, t) = A_{\mathbb{P}}\; \xi^{\,1 - 2\alpha_{\mathbb{P}}(0)}\; e^{-b(\xi)\,\lvert t\rvert}, \qquad b(\xi) = B_{\mathbb{P}} + 2\,\alpha'_{\mathbb{P}} \ln(1/\xi).
```

| Parameter | Meaning | H1 2006 Fit A | H1 2006 Fit B | Source |
|---|---|---|---|---|
| $`\alpha_{\mathbb{P}}(0)`$ | Pomeron intercept. Sets the $`\xi`$ dependence: $`\xi f \propto \xi^{\,2-2\alpha_{\mathbb{P}}(0)} \approx \xi^{-0.22}`$, i.e. almost flat per unit $`\ln\xi`$ | $`1.118 \pm 0.008`$ | $`1.111 \pm 0.007`$ | fitted (Table 3) |
| $`\alpha'_{\mathbb{P}}`$ | slope of the Pomeron trajectory; makes the $`t`$ slope grow slowly towards small $`\xi`$ ("shrinkage") | $`0.06^{+0.19}_{-0.06}`$ $`\mathrm{GeV}^{-2}`$ | same | fixed from H1 forward-proton data (Table 2) |
| $`B_{\mathbb{P}}`$ | $`t`$ slope of the proton-Pomeron vertex | $`5.5^{+0.7}_{-2.0}`$ $`\mathrm{GeV}^{-2}`$ | same | fixed (Table 2) |
| $`A_{\mathbb{P}}`$ | normalisation, by **convention** $`\;\xi \int_{-1}^{-\lvert t\rvert_\text{min}} f_{\mathbb{P}/p}\, dt = 1`$ at $`\xi = 0.003`$ | - | - | convention |
| $`t`$ range | $`\lvert t\rvert_\text{min} \lt \lvert t\rvert \lt 1`$ $`\mathrm{GeV}^2`$ | | | as in the H1 data |

The normalisation $`A_{\mathbb{P}}`$ has no physical meaning on its own: H1 fix it by convention and let the normalisation of the
Pomeron parton densities float in the fit, so only the product flux $`\times`$ DPDF is constrained by data. **The flux and the
parton densities of the same fit must therefore always be used together** (option `fit=`). The fits used data with
$`3\times10^{-4} \lt \xi \lt 0.03`$; above $`\xi = 0.03`$ the flux is an extrapolation. The proton transverse momentum follows
$`e^{-b(\xi)\lvert t\rvert}`$ with $`b \approx 6`$ $`\mathrm{GeV}^{-2}`$, i.e. $`\langle\lvert t\rvert\rangle \approx 0.17`$ $`\mathrm{GeV}^2`$.

<p align="center"><img src="docs/figures/flux_xi.png" width="520">&nbsp;<img src="docs/figures/t_distribution.png" width="440"><br>
<em>Fig. 2. Left: ξ f(ξ) integrated over |t| < 1 GeV² for the Pomeron (Fit A, Fit B) and for the Reggeon term (×n_ℝ, band:
α_ℝ(0) = 0.5 ± 0.1, n_ℝ = (1.4 ± 0.4)×10⁻³), with the range of the H1 data and the 2017 PPS acceptance. Right: |t| distribution
of the intact proton at three values of ξ (Fit B).</em></p>

### 2.4 Pomeron parton densities $`f_{i/\mathbb{P}}(\beta, \mu^2)`$

H1 parametrise the quark-singlet and gluon densities of the Pomeron at a starting scale $`Q_0^2`$ and evolve them with NLO
DGLAP (H1 2006, Sec. 5):

```math
\beta\, f_i(\beta, Q_0^2) \;=\; A_i\; \beta^{B_i}\, (1-\beta)^{C_i}\; e^{-0.01/(1-\beta)}, \qquad i = q \text{ (light-quark singlet, } u=d=s=\bar u=\bar d=\bar s\text{)},\ g \;\;(B_g = 0).
```

| | $`Q_0^2`$ [$`\mathrm{GeV}^2`$] | $`A_q`$ | $`B_q`$ | $`C_q`$ | $`A_g`$ | $`C_g`$ |
|---|---|---|---|---|---|---|
| Fit A | 1.75 | $`1.06 \pm 0.32`$ | $`2.30 \pm 0.36`$ | $`0.57 \pm 0.15`$ | $`0.15 \pm 0.03`$ | $`-0.95 \pm 0.20`$ |
| Fit B | 2.5 | $`0.70 \pm 0.11`$ | $`1.50 \pm 0.12`$ | $`0.45 \pm 0.09`$ | $`0.37 \pm 0.02`$ | $`0`$ (fixed) |

Values from H1 2006, Table 3 (experimental uncertainties). The gluon is only weakly constrained by inclusive DIS; Fit A and
Fit B describe the data equally well and differ mainly in the gluon at large $`\beta`$. The fits are valid for
$`Q^2 \ge 8.5`$ $`\mathrm{GeV}^2`$, $`\beta \le 0.8`$ and $`M_X \gt 2`$ GeV. The densities are **not** normalised to unit momentum sum (the
Pomeron momentum sum is about 0.5 with this flux convention). Pythia 8.312 provides them as `PDF:PomSet` 3 (Fit A NLO),
4 (Fit B NLO) and 6 (Fit B LO); the generator uses the same Pythia grids. Note that the signal evaluates them at
$`\mu = 1/\rho \approx 1.7`$ to $`8`$ GeV (Sec. 2.7), partly below the fitted $`Q^2`$ range, and at small $`\beta`$ (median $`10^{-2}`$ to $`10^{-1}`$).

<p align="center"><img src="docs/figures/pomeron_gluon.png" width="820"><br>
<em>Fig. 3. Gluon density of the Pomeron, β g(β, μ²), at μ² = 4 and 100 GeV² for the H1 2006 fits available in Pythia, and the
pion gluon density (GRV LO) used for the Reggeon term.</em></p>

### 2.5 Reggeon (sub-leading) exchange

The second term of the factorisation formula has the same Regge form with a lower trajectory,
$`\alpha_{\mathbb{R}}(t) = \alpha_{\mathbb{R}}(0) + \alpha'_{\mathbb{R}}\, t`$, its own slope $`B_{\mathbb{R}}`$, the same normalisation
convention, an overall factor $`n_{\mathbb{R}}`$, and the parton densities of a meson (H1 2006, Eq. 15):

| Parameter | Meaning | Value (H1 2006) |
|---|---|---|
| $`\alpha_{\mathbb{R}}(0)`$ | Reggeon intercept; $`\xi f_{\mathbb{R}} \propto \xi^{2-2\alpha_{\mathbb{R}}(0)} = \xi^{1.0}`$, so the term grows with $`\xi`$ | $`0.50 \pm 0.10`$ (fixed, Table 2) |
| $`\alpha'_{\mathbb{R}}`$ | slope of the Reggeon trajectory | $`0.3^{+0.6}_{-0.3}`$ $`\mathrm{GeV}^{-2}`$ (fixed) |
| $`B_{\mathbb{R}}`$ | $`t`$ slope | $`1.6^{+0.4}_{-1.6}`$ $`\mathrm{GeV}^{-2}`$ (fixed) |
| $`n_{\mathbb{R}}`$ | normalisation | Fit A: $`(1.7 \pm 0.4\,{}^{+1.5}_{-0.8})\times10^{-3}`$; Fit B: $`(1.4 \pm 0.4)\times10^{-3}`$ (fitted) |
| $`f_{i/\mathbb{R}}`$ | parton densities of the Reggeon | taken from a fit to pion structure-function data; here the GRV LO pion of Pythia is used for estimates |

H1 find that the Reggeon "accounts for around 30% (10%) of the cross section at $`x_{\mathbb{P}} = 0.03`$ (0.01) and is negligible
at lower $`x_{\mathbb{P}}`$". For the gluon-initiated instanton at the low scale $`\mu = 1/\rho`$ its share is larger (Fig. 4). The
generator includes the Pomeron term only; the Reggeon term is added as an exact per-event weight
$`1 + n_{\mathbb{R}}\, f_{\mathbb{R}}(\xi)\, \beta g_\pi(\beta,\mu^2) / \big(f_{\mathbb{P}}(\xi)\, \beta g_{\mathbb{P}}(\beta,\mu^2)\big)`$ (Step 7).

<p align="center"><img src="docs/figures/reggeon_fraction.png" width="520"><br>
<em>Fig. 4. Reggeon share of the gg → I cross section versus ξ for M = 20 and 50 GeV, at μ = 1/ρ (solid) and μ = M/2 (dashed);
bands: n_ℝ = (1.0-1.8)×10⁻³ and α_ℝ(0) = 0.6-0.4.</em></p>

### 2.6 Rapidity-gap survival $`S^2`$

$`S^2`$ is the probability that no additional soft interaction between the two protons destroys the colour-singlet
configuration; when it happens, the gap is filled and the proton breaks up or loses its momentum. It therefore applies to a
proton-tagged selection as well as to a rapidity-gap selection:

```math
\sigma_{pp} \;=\; S^2 \times \sigma_\text{factorised}.
```

The generator multiplies all weights by a constant (`S2=`; the code default is 1). An event-dependent alternative is Pythia's
dynamic gap survival (Rasmussen and Sjöstrand), in which a hard-diffractive event survives only if the full pp system has no
MPI beyond the diffractive one; with a $`gg \to H(M)`$ stand-in at the instanton mass and CP5 it gives
$`S^2 = 0.030 \pm 0.001`$, flat in $`\xi`$ ($`10^{-4}`$ to $`0.5`$), $`M`$ (20-100 GeV) and rapidity (Step 7).

### 2.7 Instanton production and final state

$`\hat\sigma_{gg\to I}(M)`$, the instanton size $`\rho`$ (given as $`1/\rho`$), the running coupling $`\alpha_s(1/\rho)`$ and the mean
number of gluons $`\langle n_g\rangle`$ are taken from Khoze, Khoze, Milne and Ryskin (KKMR, Table 1) for $`20 \le M \le 150`$ GeV.
The table includes the gluon-virtuality form factor $`e^{-Q(\rho+\bar\rho)}`$ with $`Q = Q_1 + Q_2 = 2 + 1`$ GeV (Pomeron-side and
proton-side gluon) and $`\alpha_s(m_\tau) = 0.32`$ frozen at 0.35 below $`1/\rho = 1.45`$ GeV. Between the table nodes
$`\hat\sigma`$ is interpolated linearly in $`\ln\hat\sigma`$ (option `interp=`); below 20 GeV only an extrapolation is available
(`lowmass=1`).

Final state in the instanton rest frame: $`n_g`$ gluons with $`n_g \sim \text{Poisson}(\langle n_g\rangle(M))`$, plus one right-handed
quark-antiquark pair $`q_R\bar q_L`$ per light flavour ($`N_f`$ flavours, the chirality violation of the instanton), distributed
isotropically (flat phase space, RAMBO). Colour flow: random colour lines including the incoming gluons, or a colour-singlet
instanton (option `colour=`). The event scale written to the LHE file (SCALUP) is $`1/\rho`$ or $`M`$ (option `shower=`).

<p align="center"><img src="docs/figures/kkmr_inputs.png" width="820"><br>
<em>Fig. 5. KKMR inputs: instanton cross section, inverse instanton size and mean gluon multiplicity versus M.</em></p>

### 2.8 Hadronisation, Pomeron remnant and MPI

Events are hadronised with Pythia 8.312 using the CMS common settings and the CP5 tune. In Pythia the mean number of MPI is
set by the ratio of the perturbative parton-parton cross section $`\sigma_\text{int}`$ (regularised below a scale $`p_{T0}`$) to a
non-diffractive cross section, $`\langle n_\text{MPI}\rangle \approx \sigma_\text{int}/\sigma_\text{ND}`$. For a Pomeron-proton
system Pythia's own diffraction model replaces $`\sigma_\text{ND}`$ by an effective Pomeron-proton cross section,

```math
\sigma_{\mathbb{P}p}(M_X) = \sigma_{\mathbb{P}p}(m_\text{ref})\left(\frac{M_X}{m_\text{ref}}\right)^{p},
```

(`Diffraction:sigmaRefPomP`, `Diffraction:mRefPomP` = 100 GeV, `Diffraction:mPowPomP` = $`p`$). It is not a measurable cross
section but the main tunable parameter of high-mass diffraction: a smaller value gives more MPI, and its value is tied to the
normalisation of the Pomeron parton densities. Pythia does not run MPI for an LHE beam that is a Pomeron (PDG 990), so the
Pomeron beam is relabelled as a $`\pi^+`$ with its own cross sections (`SigmaTotal:mode = 0`, diffraction off):
$`\sigma_\text{ND}^{\pi p} = \sigma_\text{tot} - \sigma_\text{el}`$ is chosen such that soft systems hadronised through the
stand-in reproduce the charged multiplicity of Pythia's Pomeron-proton model at the same mass (`validation/mpi/piCal`).
MPI and showers start at SCALUP according to Pythia's `pTmaxMatch` rules (for a final state of quarks and gluons only, MPI
and showers start at SCALUP). Particles with $`c\tau \gt 10`$ mm are left stable, as in CMS.

### 2.9 Intact proton and PPS tag

The intact proton is not written to the event. Its kinematics are fully determined by the truth variables: side (which beam),
$`\xi`$ (the representative value of the slice) and $`\lvert t\rvert`$, sampled from $`e^{-b(\xi)\lvert t\rvert}`$ within
$`\lvert t\rvert_\text{min} \lt \lvert t\rvert \lt 1`$ $`\mathrm{GeV}^2`$: $`E' = (1-\xi)E_\text{beam}`$, $`p_T' \simeq \sqrt{\lvert t\rvert}`$, uniform
azimuth. PPS measures $`\xi`$ (and $`t`$ for protons reconstructed from both Roman pots of an arm). The tag is applied at analysis
level with a relative acceptance $`A(\xi)`$ per arm measured in data and a plateau acceptance $`\times`$ efficiency $`\varepsilon`$
(Step 5).

### 2.10 Summary of assumptions

| ID | Assumption | Consequence / test |
|---|---|---|
| A1 | Diffractive factorisation, multiplied by a gap-survival factor $`S^2`$ (Sec. 2.6) | overall normalisation if $`S^2`$ is constant; Pythia's dynamic model gives $`S^2 \approx 0.03`$, flat in $`\xi`$, $`M`$, $`y`$ |
| A2 | H1 2006 flux and parton densities, extrapolated beyond their measured range ($`\xi \gt 0.03`$, $`Q^2 \lt 8.5`$ $`\mathrm{GeV}^2`$) | at $`\mu = 1/\rho`$ the Reggeon share is negligible below $`\xi = 0.01`$ and grows to 15-90 % at $`\xi = 0.05`$ to $`0.2`$ for $`M`$ = 50-20 GeV (Fig. 4) |
| A3 | KKMR $`\hat\sigma(M)`$ for $`gg \to I`$, $`20 \le M \le 150`$ GeV | below 20 GeV only by extrapolation |
| A4 | Instanton final state: Poisson($`\langle n_g\rangle`$) gluons + one $`q_R\bar q_L`$ pair per flavour, isotropic in the rest frame | parameters B3-B6 |
| A5 | One representative $`\xi`$ per slice (exact Pomeron beam energy in the LHE) | slices must be narrow; the cross section is integrated exactly over each slice |
| A6 | The intact proton is not in the event record | $`\xi`$, $`\lvert t\rvert`$ and the side are truth only; the PPS tag is emulated (Steps 5-6) |
| A7 | $`\lvert t\rvert`$ integrated up to 1 $`\mathrm{GeV}^2`$ | as in the H1 fits |
| A8 | MPI and remnant of the Pomeron-proton system modelled by a $`\pi^+`$ beam (Sec. 2.8), calibrated to Pythia's Pomeron-proton model | calibration done for soft systems at low $`\xi`$ only (Sec. 8) |
| A9 | Hadronisation with SCALUP = $`1/\rho`$ or $`M`$ and Pythia's default $`p_T^\text{max}`$ matching | with SCALUP = $`1/\rho`$ MPI, ISR and FSR start at about 2 GeV; the choice changes the charged multiplicity strongly (Step 7) |
| A10 | Pileup and HF noise come from data or from the CMS detector simulation, not from the generator | Step 4 or overlay of data crossings |

---

## 3. Parameter card (free parameters)

Set every row explicitly. "Where" gives the option or the line to change. Defaults that the code applies **silently** if you do
not set them are listed in the last column, so that nothing is chosen for you by accident. Symbols are defined in Section 2.

### A. Kinematic range

| # | Parameter | Where | Options / range | Feasibility study | Silent code default |
|---|---|---|---|---|---|
| A1 | $`\sqrt{s}`$ | `InstantonGenSD sqrts=` | GeV | 13000 | 13000 |
| A2 | $`\xi`$ range | `xPlo= xPhi=` per run | within the PPS acceptance (Step 5 measures it) | 0.0200-0.2239 | none (required) |
| A3 | $`\xi`$ slicing | one run per slice | slice width; one representative $`\xi`$ per slice (A5) | 7 slices, equal in $`\log_{10}\xi`$ (step 0.15) | - |
| A4 | instanton mass window $`[M_\text{min}, M_\text{max}]`$ | `Mmin= Mmax=` | 20-150 GeV (KKMR table); `lowmass=1` allows 10-20 GeV by extrapolation | 4 bins: 20-30, 30-45, 45-70, 70-150 | Mmin=20, **Mmax=60** |
| A5 | proton sides | `orient=` | both / minus / plus | both | both |

### B. Instanton hard process (Sec. 2.7)

| # | Parameter | Where | Options | Feasibility study | Silent default |
|---|---|---|---|---|---|
| B1 | $`\hat\sigma(M)`$, $`1/\rho(M)`$, $`\alpha_s(M)`$, $`\langle n_g\rangle(M)`$ | `InstantonGenSD/include/KKMRTable.h` | KKMR Table 1 is the only table implemented | KKMR Table 1 | - |
| B2 | interpolation of $`\hat\sigma`$ between nodes | `interp=` | log (linear in $`\ln\hat\sigma`$) / lin | log | log |
| B3 | distribution of $`n_g`$ | fixed in `src/FinalState.cc` | Poisson($`\langle n_g\rangle`$) (code change needed otherwise) | Poisson | - |
| B4 | number of flavours $`N_f`$ in the $`q_R\bar q_L`$ pairs | `nf=` | 1-5 | 4 (u, d, s, c) | 4 |
| B5 | colour flow | `colour=` | random / singlet | random | random |
| B6 | final-state kinematics | fixed (`include/rambo.h`) | isotropic in the instanton rest frame | isotropic | - |

### C. Diffractive model (Sec. 2.2-2.6)

| # | Parameter | Where | Options | Feasibility study | Silent default |
|---|---|---|---|---|---|
| C1 | Pomeron flux ($`\alpha_{\mathbb{P}}(0)`$, $`\alpha'_{\mathbb{P}}`$, $`B_{\mathbb{P}}`$, $`A_{\mathbb{P}}`$) and its paired parton densities | `fit=` | H1 2006 Fit A / Fit B (Sec. 2.3) | B | B |
| C2 | Pomeron parton-density set | `pomset=` (overrides C1's densities only) | `PDF:PomSet` 3 = Fit A NLO, 4 = Fit B NLO, 6 = Fit B LO (5 = H1 2007 jets, flux not refitted) | 4 | from C1 |
| C3 | Reggeon term ($`n_{\mathbb{R}}`$, $`\alpha_{\mathbb{R}}(0)`$, $`\alpha'_{\mathbb{R}}`$, $`B_{\mathbb{R}}`$, $`f_{i/\mathbb{R}}`$) | not in the generator; reweighting (Step 7) | off / on with values within the H1 uncertainties (Sec. 2.5); choice of meson parton densities | off (studied as a variation) | off |
| C4 | proton parton densities $`g_p`$ | `pdf= pdfid=` | any LHAPDF set | NNPDF31_nnlo_as_0118 (303600) | same |
| C5 | factorisation scale $`\mu`$ | `scale=` | rho ($`\mu = 1/\rho`$ on both sides) / virt (2 GeV Pomeron side, 1 GeV proton side) / mass ($`\mu = M`$) | rho | rho |
| C6 | gap survival $`S^2`$ | `S2=` (constant) | constant value, or an event-dependent model (Sec. 2.6) | 0.1 | **1.0** |

### D. Parton shower, MPI and hadronisation (Sec. 2.8)

| # | Parameter | Where | Options | Feasibility study | Silent default |
|---|---|---|---|---|---|
| D1 | event scale SCALUP | `InstantonGenSD shower=` (or `SCALUP_MODE=M` in `had_pps.py`) | rho ($`1/\rho \approx 1.7`$ to $`8`$ GeV) / mass ($`M`$) | rho | rho |
| D2 | MPI and shower $`p_T^\text{max}`$ matching | extra Pythia settings `MultipartonInteractions:pTmaxMatch`, `SpaceShower:pTmaxMatch`, `TimeShower:pTmaxMatch` | 0 (Pythia default), 1, 2 (kinematic limit) | Pythia defaults | Pythia defaults |
| D3 | MPI model of the Pomeron-proton system | `hadronizeHepMC.cc`, `had_pps.py` | $`\pi^+`$ stand-in with free $`\sigma_\text{tot}`$, $`\sigma_\text{el}`$ (`SigmaTotal:sigmaTot`, `SigmaTotal:sigmaEl`), $`\sigma_\text{ND}^{\pi p} = \sigma_\text{tot}-\sigma_\text{el}`$; or keep the 990 beam with `PartonLevel:MPI = off` | $`\sigma_\text{tot}`$ = 26 mb, $`\sigma_\text{el}`$ = 1 mb ($`\sigma_\text{ND}^{\pi p}`$ = 25 mb) | as in code |
| D4 | calibration target of D3 | `validation/mpi/piCal` | Pythia's Pomeron-proton model: $`\sigma_{\mathbb{P}p}(m_\text{ref})`$, $`m_\text{ref}`$, $`p`$ (Sec. 2.8), itself fitted to data | $`\sigma_{\mathbb{P}p}`$ = 7 mb, $`p = 0`$, calibrated at low $`\xi`$ only | Pythia: 10 mb, $`p = 0`$ |
| D5 | underlying tune | settings block in `hadronizeHepMC.cc` / `had_pps.py` | CMS common settings + CP5; Monash via `pythiaCheck tune=1` | CP5 | CP5 |
| D6 | decays at generator level | `ParticleDecays:limitTau0`, `tau0Max` | CMS convention: $`c\tau \gt 10`$ mm stable | CMS convention | CMS convention |

### E. Intact proton and PPS tag (Sec. 2.9)

| # | Parameter | Where | Options | Feasibility study |
|---|---|---|---|---|
| E1 | $`t`$ distribution of the proton | from the flux (C1): $`e^{-b(\xi)\lvert t\rvert}`$ | fixed by C1 | H1 Fit B |
| E2 | PPS relative acceptance $`A(\xi)`$ per arm | `acc_pps.py` (Step 5) | measured from data protons / Pythia inclusive protons (shape only); alternative: official PPS simulation | data-derived shape, multiRP and singleRP |
| E3 | PPS plateau acceptance $`\times`$ efficiency $`\varepsilon`$ | `count_pps.py eps=` | not measured (Step 5) | 0.8 nominal, 0.5-1.0 varied |
| E4 | $`t`$ acceptance | not modelled | - | assumed 1 |
| E5 | proton reconstruction | `count_pps.py kind=` | multiRP (both pots of an arm) / singleRP | multiRP |

### F. Running conditions and selection

| # | Parameter | Where | Options | Feasibility study |
|---|---|---|---|---|
| F1 | integrated luminosity $`L`$ | `count_pps.py L=` | 2017H ZeroBias parking 51.8 $`\mathrm{nb}^{-1}`$ (21.6 $`\mathrm{nb}^{-1}`$ on disk), or other | 51.8e-3 $`\mathrm{pb}^{-1}`$ |
| F2 | mean number of collisions per crossing $`\mu_\text{PU}`$ | `count_pps.py mu=` | from luminosity (2.55) or from the vertex-multiplicity fit (2.75) | 2.55 |
| F3 | definition of "one collision" | `count_pps.py pu=` | strict ($`e^{-\mu_\text{PU}}`$) / one reconstructed good vertex (0.145, measured in data) | strict |
| F4 | tracker activity | `count_pps.py nmin=` | $`N_\text{ch}`$ threshold (charged, $`p_T \gt 0.5`$ GeV, $`\lvert\eta\rvert \lt 2.4`$) | $`\ge 1`$ |
| F5 | pileup in the detector simulation | `production/chain/templates/tmpl_DIGI_cfg.py` | campaign default ("E7TeV_AVE_2_BX2808", N = 3 MinBias); reweight to F2 at analysis level | campaign default |

---

## 4. Repository layout

| Path | Content |
|---|---|
| `InstantonGenSD/` | parton-level generator (C++, ROOT, LHAPDF, Pythia 8 for the Pomeron PDFs); its own `README.md` documents the generator in detail |
| `InstantonGenSD/src/InstantonGenSD.cc` | main program, options (`InstantonGenSD` without arguments prints the usage) |
| `InstantonGenSD/include/KKMRTable.h`, `src/KKMRTable.cc` | KKMR Table 1 |
| `InstantonGenSD/include/Diffraction.h`, `src/Diffraction.cc` | H1 2006 flux and Pomeron gluon |
| `InstantonGenSD/src/FinalState.cc` | instanton final state and colour flow |
| `InstantonGenSD/test/hadronizeHepMC.cc` | Pythia 8.312 hadronisation of the LHE to HepMC2 (input of the CMS simulation) |
| `InstantonGenSD/test/pythiaCheck.cc`, `test/CentralObs.h` | standalone hadronisation with a dump of central observables |
| `InstantonGenSD/validation/reggeon/` | Pomeron/pion gluon tables (`gtab2.cc`), Reggeon ratio (`ratio.py`), per-event reweighting (`reweight.py`) |
| `InstantonGenSD/validation/mpi/piCal.cc` | calibration of the pi+ stand-in sigma_ND against Pythia's Pomeron-proton model (parameter D4) |
| `InstantonGenSD/validation/gapsurv/` | Pythia dynamic gap survival (`dynS2.py`, `s2_analyse.py`) and leading protons (`leadP.py`) |
| `production/analysis/pps_sig/` | PPS-region signal: generation (`gen_pps.sh`), hadronisation (`had_pps.py`, `had_all.sh`), PPS acceptance (`run_pps_spectrum.sh`, `pps_proton_spectrum_fwlite.py`, `proton_spectrum.py`, `acc_pps.py`), yields (`count_pps.py`), studies (`scale_var.sh`, `scale_cmp.py`, `rms_origin.py`) |
| `production/analysis/pps_sig/data/` | measured PPS proton spectrum (`pps_singleRP.npy`, `pps_multiRP.npy`) |
| `production/analysis/colliding_bx_run307076.txt` | colliding bunch crossings of run 307076 (input of the PPS spectrum) |
| `production/setup_release.sh` | creates CMSSW_10_6_30_patch1 in `production/`, installs and builds the packages |
| `production/cmssw_packages/Instanton/` | CMSSW packages: `GenFilters` (external-HepMC customisation, ntuple config, event table), `HFTables` (HF tower/rechit tables); installed into the release by `production/setup_release.sh` |
| `docs/` | figures of Section 2 (`figures/`), their inputs (`data/sigma_slices.csv`) and the script that makes them (`make_figures.py`) |
| `production/chain/` | detector-simulation chain: `job.sh` (batch job), `cms_steps_v2.sh` (CMSSW steps), `templates/` (step configurations; `tmpl_DIGI_cfg.py` contains the expanded pileup file list), `condor/sig.sub` |

---

## 5. Prerequisites and build

- lxplus (EL9) or an EL9 machine with CVMFS; for the CMS steps the EL7 container `/cvmfs/cms.cern.ch/common/cmssw-el7`.
- A grid proxy for remote data/MC access: `voms-proxy-init -voms cms -valid 192:00` (for HTCondor jobs copy it to AFS and use
  `x509userproxy = <path>` in the submit file).
- Python 3 with numpy, uproot, awkward (system python on lxplus) for the analysis scripts; the Pythia python bindings come from LCG.

**Generator and standalone Pythia programs** (LCG_106 view provides ROOT, LHAPDF 6.5, Pythia 8.312, HepMC 2.06.11):

```bash
cd InstantonGenSD && source setup.sh && make   # InstantonGenSD, test/pythiaCheck, test/hadronizeHepMC, validation/mpi/piCal,
                                               # validation/reggeon/gtab2
./InstantonGenSD                               # prints all options
```

**Gluon-density tables** used by the reweighting (Step 7) and by `count_pps.py`:

```bash
cd InstantonGenSD/validation/reggeon && ./gtab2 $(dirname $(pythia8-config --xmldoc))/pdfdata/ > gtab2.txt
```

**pi+ stand-in calibration** (parameter D4): `InstantonGenSD/validation/mpi/piCal sND [xP=0.003] [nEv=5000] ["Setting = value" ...]`
prints the mean number of MPI and N_ch of the stand-in, to be compared with Pythia's soft single diffraction at your
`Diffraction:sigmaRefPomP` (and `mRefPomP`, `mPowPomP`) at the same diffractive mass.

**CMSSW release for the detector simulation** (only needed for Step 4 and for the PPS spectrum in Step 5):

```bash
/cvmfs/cms.cern.ch/common/cmssw-el7 -- bash production/setup_release.sh    # release + Instanton packages, built
```

---

## 6. Step-by-step simulation

The worked example uses one xi slice and one mass bin; repeat for every (xi slice, mass bin) of your parameter card.
Replace every `<...>` with your choice from Section 3.

### Step 1 - Parton-level events (LHE)

```bash
source /cvmfs/sft.cern.ch/lcg/views/LCG_106/x86_64-el9-gcc13-opt/setup.sh
TAG=s_x0_m0
InstantonGenSD/InstantonGenSD sqrts=<A1> xPlo=<A2 lo> xPhi=<A2 hi> Mmin=<A4 lo> Mmax=<A4 hi> orient=<A5> \
    interp=<B2> nf=<B4> colour=<B5> fit=<C1> pomset=<C2> pdf=<C4> pdfid=<C4 id> scale=<C5> S2=<C6> shower=<D1> \
    nev=<events> seed=<seed> out=$TAG > $TAG.gen.txt
```

Outputs:
- `$TAG_minus.lhe`, `$TAG_plus.lhe`: unweighted events, one file per proton side (beams: proton + Pomeron, PDG 990).
- `$TAG.root`: truth, tree `events` (side, xP, absT, beta, x, M, yInst, invRho, alphaS, nG, weight, weightAlt[3], parton four-vectors)
  and tree `run` (slice, flux integral Phi, sigma, alternative sigmas, ...).
- `$TAG.gen.txt`: the log; the line `sigma(slice) = ...` is the cross section of the slice in pb (both sides, S2 included) used
  for normalisation. `weightAlt` holds per-event ratios for (Fit A, scale virt, scale mass).

Batch version for all slices: `production/analysis/pps_sig/gen_pps.sh` (edit its xi edges, mass bins, seeds and options; it
hard-codes `sqrts=13000 S2=0.1 orient=both`).

**Naming convention used by the later scripts:** `TAG = s_x<i>_m<j>`, with `i` the index of the xi slice in `EDGES`
(`acc_pps.py`, `count_pps.py`) and `j` the mass bin. `acc_pps.py` treats an index beyond the last slice as a low-xi
reference sample; `count_pps.py` reads `s_x[0-6]_m?` (seven slices), so edit that pattern if you change the slicing.

### Step 2 - Pomeron beam -> pi+ stand-in (needed for MPI, Sec. 2.8)

```bash
sed '0,/^2212 990 /s//2212 211 /' ${TAG}_minus.lhe > ${TAG}_minus_pi.lhe     # beam B is the Pomeron
sed '0,/^990 2212 /s//211 2212 /' ${TAG}_plus.lhe  > ${TAG}_plus_pi.lhe      # beam A is the Pomeron
```

Only the beam identifiers of the `<init>` line change; the events are untouched. (`had_pps.py` does this itself.)
To hadronise without MPI instead, keep the 990 files and add `"PartonLevel:MPI = off"`.

### Step 3a - Particle-level hadronisation and observables (no detector)

```bash
cd production/analysis/pps_sig            # files $TAG_{minus,plus}.lhe, $TAG.root, $TAG.gen.txt in this directory
source /cvmfs/sft.cern.ch/lcg/views/LCG_106/x86_64-el9-gcc13-opt/setup.sh
python3 had_pps.py $TAG [nmax]             # -> ${TAG}_obs.npz
```

`had_pps.py` applies the settings of D3, D5, D6 and writes per event: side, xi, \|t\|, M, instanton rapidity, N_ch, eta RMS, S_T,
<eta>, visible HF energy per side and xi reconstructed from visible particles. Options through the environment:
`EXTRA="Key = value;Key = value"` (extra Pythia settings, appended last, e.g. D2 or a different D3 sigmaTot),
`SCALUP_MODE=M` (D1 = M by rewriting the LHE), `SUFFIX=_name` (output tag). All tags: `had_all.sh`.

### Step 3b - Hadronisation for the detector simulation (HepMC2)

```bash
InstantonGenSD/test/hadronizeHepMC ${TAG}_minus_pi.lhe events_minus.hepmc -1 <seed>   ["Setting = value" ...]
InstantonGenSD/test/hadronizeHepMC ${TAG}_plus_pi.lhe  events_plus.hepmc  -1 <seed+1> ["Setting = value" ...]
```

Same settings as Step 3a (CMS common + CP5 + D3). The hadronisation is done outside CMSSW because the Pythia 8.240 of
CMSSW_10_6 drops LHE events with a very soft Pomeron-side gluon (`ProcessContainer::constructProcess: setting mass failed`,
3-50 % of the events depending on x_P and M); Pythia 8.312 accepts them.

### Step 4 - CMS detector simulation (UL 2017 low-PU conditions)

Chain (all in CMSSW_10_6_30_patch1, global tag `106X_mc2017_realistic_v9For2017H_v1`, era Run2_2017, as the official
RunIILowPUSummer20UL17 campaign):

| Step | Configuration | Notes |
|---|---|---|
| GEN-SIM | `production/chain/templates/tmpl_GENSIM_cfg.py` | reads HepMC via `MCFileSource` (`Instanton/GenFilters/python/externalHepMC.py`); beam spot Realistic25ns13TeVEarly2017Collision |
| DIGI-L1-DIGI2RAW-HLT | `tmpl_DIGI_cfg.py` | pileup mixing (F5), HLT:@fake |
| RECO | `tmpl_RECO_cfg.py` | keeps HF towers (`towerMaker`) and rechits (`hfreco`) |
| MiniAOD | `tmpl_MINI_cfg.py` | `run2_miniAOD_UL` |
| ntuple | `Instanton/GenFilters/test/instantonNtuple_cfg.py isMC=True hfTowers=True` | tracks with impact parameters, HF candidates/towers/rechits, vertices, beam spot, generator particles |

Driver: `production/chain/cms_steps_v2.sh <workdir> <tag>` (run inside `cmssw-el7`; it merges all `events*.hepmc` in `<workdir>`
into one file, because `MCFileSource` reads only the first file and stops at blank lines). Batch job doing Steps 1-4 for one slice:
`production/chain/job.sh sig <tag> <nev> <seed> <xPlo> <xPhi> <Mmin> <Mmax>`, submitted with `production/chain/condor/sig.sub`.
**`job.sh` hard-codes `S2=0.1 orient=both` and the output EOS path**: edit them to your parameter card before submitting
(Section 9). Do not edit `cms_steps_v2.sh` while jobs run (bash reads scripts incrementally; `job.sh` copies it to the job
directory for this reason).

The detector simulation contains no proton and no PPS (assumption A6).

### Step 5 - PPS acceptance (data-derived shape)

1. Measured proton spectrum (UL ZeroBias MiniAOD, colliding bunch crossings of run 307076):
   ```bash
   bash production/analysis/pps_sig/run_pps_spectrum.sh     # -> data/pps_{singleRP,multiRP}.npy, prints the number of crossings
   ```
2. Predicted proton spectrum per inelastic collision (Pythia 8.312, CP5 + your D4 choice; edit the settings in the script):
   ```bash
   cd production/analysis/pps_sig && python3 proton_spectrum.py <n_collisions> > proton_spectrum.log   # -> proton_spectrum.npy
   ```
   (`acc_pps.py` reads the number of collisions from `proton_spectrum.log`.)
3. Relative acceptance per arm and xi bin = (data protons per crossing) / (mu x Pythia protons per collision), normalised to its
   plateau:
   ```bash
   python3 acc_pps.py      # set MU (F2), NCROSS (printed in 1.) and EDGES (your A3 slicing) at the top of the script
   ```
   The raw ratio exceeds 1 in the plateau (1.3-1.9 for multiRP; singleRP counts each Roman pot), so Pythia under-predicts
   leading protons and only the **shape** is used; the plateau acceptance x efficiency is the free parameter E3.
4. Copy the printed relative acceptance into `AREL` of `count_pps.py`.

### Step 6 - Normalisation and expected yield

Per event: w = sigma(slice) / N_events(slice) [pb] (from `$TAG.gen.txt`), and the expected number of PPS-tagged events is

    N = Sum_events  w * A_arm(xi) * E3 * P(one collision; F2, F3) * L(F1) * [N_ch >= F4]

with the arm given by the proton side (side -1: proton towards -z, arm 1; side +1: towards +z, arm 0; verified with
xi reconstructed from all visible particles). Script:

```bash
cd production/analysis/pps_sig && python3 count_pps.py      # nominal choice = defaults of count(); variations printed below it
```

`count(kind, nmin, L, mu, eps, S2, rw, pu)` takes E5, F4, F1, F2, E3, C6, a per-event reweighting factor (Step 7) and F3.
It also saves `signal_pps_events.npz` (per-event arrays) for further analysis.

---

## 7. Model variations

| Variation | Method | Code |
|---|---|---|
| Fit A, scale virt, scale mass | per-event weights `weightAlt` in the truth tree | `$TAG.root` |
| Fit B LO DPDF | exact per-event reweighting with the gluon tables | `InstantonGenSD/validation/reggeon/reweight.py` |
| Reggeon term (C3) | per-event weight 1 + n_IR F_IR(xi) g_pi(beta, mu^2) / (F_IP(xi) g_IP(beta, mu^2)) | `reweight.py`, `count_pps.py` (`REG(n_IR, alpha0)`) |
| Gap survival (C6) | constant: `S2=` or `count(S2=...)`; dynamic: Pythia `Diffraction:doHard` with a gg -> H(M) stand-in, S2 = N(MPI-checked)/N(unchecked) | `InstantonGenSD/validation/gapsurv/dynS2.py`, `run_dyn.sh`, `s2_analyse.py` |
| SCALUP / MPI pTmax (D1, D2) | re-hadronise the same LHE events | `production/analysis/pps_sig/scale_var.sh`, `scale_cmp.py` |
| Stand-in MPI cross section (D3) | re-hadronise with `EXTRA="SigmaTotal:sigmaTot = <value>"` (sigmaEl fixed) | `had_pps.py` |
| MPI off | `EXTRA="PartonLevel:MPI = off"` | `had_pps.py`, `rms_origin.py` |
| Colour flow (B5), N_f (B4), interpolation (B2), mass window (A4) | regenerate (Step 1) | `InstantonGenSD` |

Sizes found in the feasibility study (reference only): PDF scale x0.28 (2/1 GeV) to x12 (M); Fit A x0.8; Fit B LO x1.36;
Reggeon x1.4-4.2 at xi 0.05-0.15 (negligible below xi 0.01); dynamic S2 = 0.030 +- 0.001; SCALUP = M or MPI to the kinematic
limit: P(N_ch >= 20) x1.5-3.

---

## 8. Known limitations and open items

1. **No intact proton and no PPS simulation** (A6): the tag efficiency in t, the proton reconstruction efficiency (E3) and
   pileup protons are not simulated. The PPS direct simulation of CMSSW_10_6 could be added after appending the proton
   (energy (1 - xi) E_p, pT = sqrt(\|t\|), uniform phi) to the HepMC record.
2. **Extrapolation of the diffractive model to xi > 0.03** (A2): flux, DPDF and the Reggeon contribution are not measured there.
3. **MPI of the Pomeron-proton system at large xi** (A8, D4): sigmaRefPomP was fitted to the CMS 13 TeV SD-enhanced data
   (Rivet `CMS_2018_I1680318`, diffractive masses up to a few hundred GeV) with no mass dependence (mPowPomP = 0); at xi ~ 0.1 the
   diffractive mass is ~4 TeV. The stand-in calibration was done for soft systems at low xi. A calibration with PPS-tagged
   data (N_ch, dN/deta, transverse-region activity vs leading-track pT, HF energy) in xi bins is the proposed fix.
4. **Centrality (impact-parameter) bias of the instanton**: with MPI on, the signal gains ~2x more MPI tracks than diffractive
   background at the same xi, which removes most of the instanton localisation. The size of this bias for a soft-scale
   (1/rho), high-mass object is a model question to be bracketed (no bias vs a gg -> H(M) stand-in).
5. **Non-diffractive instantons with a leading proton** pass a proton tag but are not part of this signal model.
6. The KKMR theory uncertainty on sigma_hat and the gluon-number distribution are not varied.

---

## 9. Site-specific paths to edit

Several scripts contain absolute AFS/EOS paths of the original author. Before running, replace them with your own:

| File | What |
|---|---|
| `production/chain/job.sh` | `P` (production dir), `G` (InstantonGenSD dir), `EOS` (output), and the hard-coded `S2=0.1 orient=both` |
| `production/chain/cms_steps_v2.sh` | `P` |
| `production/chain/condor/*.sub` | executable, log and proxy paths |
| `production/analysis/pps_sig/gen_pps.sh` | generator path, working directory, and the hard-coded `sqrts=13000 S2=0.1 orient=both` |
| `production/analysis/pps_sig/had_all.sh`, `scale_var.sh`, `rms_origin.py` | working directories |
| `production/chain/condor/sig.sub` | executable, log, proxy paths and the job list (xi slices, mass bins, seeds) |
| `production/analysis/pps_sig/count_pps.py` | path of `gtab2.txt`; `AREL` (from Step 5); the nominal arguments of `count()`; the `s_x[0-6]` file pattern |
| `InstantonGenSD/validation/reggeon/reweight.py` | sample paths (`SETS`) |
| `InstantonGenSD/validation/gapsurv/run_dyn.sh` | working directory |

---

## 10. References

- V.A. Khoze, V.V. Khoze, D.L. Milne, M.G. Ryskin, *Hunting for QCD instantons at the LHC in events with large rapidity gaps*,
  PRD 104 (2021) 054013, arXiv:2104.01861 (sigma_hat, 1/rho, <n_g>; Table 1).
- H1 Collaboration, *Measurement and QCD analysis of the diffractive deep-inelastic scattering cross section at HERA*,
  EPJC 48 (2006) 715, hep-ex/0606004 (Fit A / Fit B flux, DPDFs, Reggeon term; Eqs. 14-15, Tables 2-3).
- C.O. Rasmussen, T. Sjostrand, *Hard diffraction with dynamic gap survival*, JHEP 02 (2016) 142, arXiv:1512.05525.
- CMS Collaboration, *Measurement of charged-particle spectra in minimum-bias events from proton-proton collisions at 13 TeV*,
  EPJC 78 (2018) 697, arXiv:1806.11245 (SD-enhanced data used for sigmaRefPomP).
- Pythia 8.3 manual (`Diffraction.xml`: `sigmaRefPomP`, `mRefPomP`, `mPowPomP`; `MultipartonInteractions.xml`: `pTmaxMatch`).
