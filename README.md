# Diffractive instanton signal for a PPS-tagged selection (CMS 2017H low pileup, 13 TeV)

This document describes how to simulate the single-diffractive instanton signal

    p p  ->  p  +  [rapidity gap]  +  X,      X = Pomeron remnant + instanton + proton remnant

in the kinematic region where the intact proton is measured by the CMS Precision Proton Spectrometer (PPS), i.e. at fractional
proton momentum loss xi of a few 10^-2 to ~0.2. It lists the modelling steps, every assumption, every free parameter, and the
code and command for each step, so that the chain can be reproduced from scratch.

> **No parameter value in this document is a recommendation.** Every physics and analysis choice is listed in the
> [parameter card](#2-parameter-card-free-parameters) and has to be set explicitly by the user. The column "feasibility study"
> only records what was used in the exploratory study of November 2026, for reproducibility.

---

## Contents

1. [Scope and status](#1-scope-and-status)
2. [Parameter card (free parameters)](#2-parameter-card-free-parameters)
3. [Signal model and assumptions](#3-signal-model-and-assumptions)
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
| Parton-level generator (`InstantonGenSD`): diffractive flux x Pomeron PDF x proton PDF x instanton cross section, LHE output | implemented |
| Hadronisation with Pythia 8.312, including multiparton interactions (MPI) in the Pomeron-proton system | implemented (pi+ stand-in, see A8) |
| Particle-level observables for the PPS region | implemented (`had_pps.py`) |
| Full CMS detector simulation (UL 2017 low-PU conditions) | implemented (HepMC -> GEN-SIM -> DIGI+PU -> RECO -> MiniAOD -> ntuple) |
| **Intact proton in the event record** | **not implemented**: xi, \|t\| and the proton side are stored as truth only |
| **PPS simulation** | **not implemented**: the PPS tag is applied at analysis level with an acceptance shape measured in data (Step 5) |
| Reggeon (sub-leading) exchange | not in the generator; available as an exact per-event reweighting (Step 7) |

---

## 2. Parameter card (free parameters)

Set every row explicitly. "Where" gives the option or the line to change. Defaults that the code applies **silently** if you do
not set them are listed in the last column, so that nothing is chosen for you by accident.

### A. Kinematic range

| # | Parameter | Where | Options / range | Feasibility study | Silent code default |
|---|---|---|---|---|---|
| A1 | Centre-of-mass energy | `InstantonGenSD sqrts=` | GeV | 13000 | 13000 |
| A2 | xi (= x_P) range | `xPlo= xPhi=` per run | xi of the PPS acceptance (Step 5 measures it) | 0.0200-0.2239 | none (required) |
| A3 | xi slicing | one run per slice | slice width; the generator uses ONE representative xi per slice (A5 in Sec. 3), so slices must be narrow | 7 slices, equal in log10 xi (step 0.15) | - |
| A4 | Instanton mass window | `Mmin= Mmax=` | 20-150 GeV is the range of the KKMR table; `lowmass=1` allows 10-20 GeV by **extrapolation** | 4 bins: 20-30, 30-45, 45-70, 70-150 | Mmin=20, **Mmax=60** |
| A5 | Proton sides | `orient=` | both / minus / plus | both | both |

### B. Instanton hard process

| # | Parameter | Where | Options | Feasibility study | Silent default |
|---|---|---|---|---|---|
| B1 | Parton cross section sigma_hat(M), instanton size 1/rho(M), alpha_s(M), <n_g>(M) | `InstantonGenSD/include/KKMRTable.h` | KKMR Table 1 is the only table implemented (includes the gluon-virtuality form factor exp(-Q(rho+rhobar)), Q = 2+1 GeV, and alpha_s frozen at 0.35 below 1/rho = 1.45 GeV) | KKMR Table 1 | - |
| B2 | Interpolation of sigma_hat between table nodes | `interp=` | log (linear in ln sigma_hat) / lin | log | log |
| B3 | Number of gluons per event | fixed in `src/FinalState.cc` | Poisson(<n_g>(M)) per event (code change needed for other choices) | Poisson | - |
| B4 | Quark content | `nf=` | 1-5; one right-handed quark-antiquark pair per flavour | 4 (u,d,s,c) | 4 |
| B5 | Colour flow | `colour=` | random (random colour lines incl. incoming gluons) / singlet (colour-singlet instanton) | random | random |
| B6 | Final-state kinematics | fixed (`include/rambo.h`) | isotropic phase space in the instanton rest frame | isotropic | - |

### C. Diffractive model

| # | Parameter | Where | Options | Feasibility study | Silent default |
|---|---|---|---|---|---|
| C1 | Pomeron flux + Pomeron PDF (always paired) | `fit=` | H1 2006 Fit A or Fit B (flux alpha_P(0) = 1.118 / 1.111, alpha' = 0.06 GeV^-2, B = 5.5 GeV^-2, \|t\| < 1 GeV^2, normalised to x_P * Int f dt = 1 at x_P = 0.003) | B | B |
| C2 | Pomeron PDF set | `pomset=` (overrides C1's PDF only) | Pythia `PDF:PomSet` 3 = Fit A NLO, 4 = Fit B NLO, 6 = Fit B LO (5 = H1 2007 jets, flux not refitted) | 4 | from C1 |
| C3 | Reggeon (sub-leading) exchange | not in generator; reweighting in Step 7 | on/off; n_IR (H1 Fit B: (1.4 +- 0.4)e-3), alpha_IR(0) (0.50 +- 0.10), alpha'_IR (0.3 GeV^-2), B_IR (1.6 GeV^-2), Reggeon parton densities (pion PDF; GRV LO used in the reweighting) | off (studied as a variation) | off |
| C4 | Proton PDF | `pdf= pdfid=` | any LHAPDF set | NNPDF31_nnlo_as_0118 (303600) | same |
| C5 | PDF factorisation scale | `scale=` | rho (1/rho on both sides) / virt (2 GeV Pomeron side, 1 GeV proton side) / mass (M) | rho | rho |
| C6 | Rapidity-gap survival factor | `S2=` (constant, applied to all weights) | constant value, or an event-dependent model (Pythia dynamic gap survival, Step 7) | 0.1 | **1.0** |

### D. Parton shower, MPI and hadronisation

| # | Parameter | Where | Options | Feasibility study | Silent default |
|---|---|---|---|---|---|
| D1 | Event scale SCALUP (start of showers and, by Pythia's default matching, of MPI) | `InstantonGenSD shower=` (or `SCALUP_MODE=M` in `had_pps.py`) | rho (1/rho, ~1.7-8 GeV) / mass (M) | rho | rho |
| D2 | MPI / shower pTmax matching | extra Pythia settings `MultipartonInteractions:pTmaxMatch`, `SpaceShower:pTmaxMatch`, `TimeShower:pTmaxMatch` | 0 (Pythia default: start at SCALUP for a parton-only final state), 1, 2 (kinematic limit) | Pythia defaults | Pythia defaults |
| D3 | MPI model of the Pomeron-proton system | `hadronizeHepMC.cc`, `had_pps.py` | Pomeron beam relabelled pi+ (211) with own cross sections; free: `SigmaTotal:sigmaTot`, `SigmaTotal:sigmaEl` (sigma_ND = sigmaTot - sigmaEl), diffraction switched off. Alternative: keep the 990 beam and `PartonLevel:MPI = off` | sigmaTot = 26 mb, sigmaEl = 1 mb (sigma_ND = 25 mb) | as in code |
| D4 | Calibration target of D3 | `InstantonGenSD/validation/mpi/` (piCal) | sigma_ND is chosen so that soft Pomeron-proton systems via the stand-in reproduce the N_ch of Pythia's Pomeron-proton model with `Diffraction:sigmaRefPomP` (and `mRefPomP`, `mPowPomP`); that model is itself fitted to data (Sec. 8, item 3) | sigmaRefPomP = 7 mb, mPowPomP = 0, calibrated at low xi only | Pythia: sigmaRefPomP = 10 mb |
| D5 | Underlying tune | settings block in `hadronizeHepMC.cc` / `had_pps.py` | CMS common settings + CP5 (copied from CMSSW_10_6_30_patch1); Monash via `pythiaCheck tune=1` | CP5 | CP5 |
| D6 | Unstable-particle decays at generator level | `ParticleDecays:limitTau0 / tau0Max` | CMS convention: c tau > 10 mm stable (K0S, Lambda decayed by Geant4) | CMS convention | CMS convention |

### E. Intact proton and PPS tag

| # | Parameter | Where | Options | Feasibility study |
|---|---|---|---|---|
| E1 | Proton t distribution | from the flux (C1): e^{b t}, b = B + 2 alpha' ln(1/x_P) | fixed by C1 | H1 Fit B |
| E2 | PPS acceptance shape vs xi, per arm | `acc_pps.py` (Step 5) | measured from data protons / Pythia inclusive protons (shape only); alternative: official PPS simulation | data-derived shape, multiRP and singleRP |
| E3 | PPS plateau acceptance x efficiency | `count_pps.py eps=` | not measured (data/Pythia ratio > 1, see Step 5) | 0.8 nominal, 0.5-1.0 varied |
| E4 | t acceptance | not modelled | - | assumed 1 |
| E5 | Proton reconstruction type | `count_pps.py kind=` | multiRP / singleRP | multiRP |

### F. Running conditions and selection

| # | Parameter | Where | Options | Feasibility study |
|---|---|---|---|---|
| F1 | Integrated luminosity | `count_pps.py L=` | 2017H ZeroBias parking 51.8 nb^-1 (21.6 nb^-1 on disk), or other | 51.8e-3 pb^-1 |
| F2 | Mean number of collisions per crossing mu | `count_pps.py mu=` | from luminosity (2.55) or from the vertex-multiplicity fit (2.75) | 2.55 |
| F3 | "One collision" definition | `count_pps.py pu=` | strict (exp(-mu)) / one reconstructed good vertex (0.145, measured in data) | strict |
| F4 | Tracker activity | `count_pps.py nmin=` | N_ch threshold (charged, pT > 0.5 GeV, \|eta\| < 2.4) | >= 1 |
| F5 | Pileup in the detector simulation | `production/chain/templates/tmpl_DIGI_cfg.py` | campaign default: "E7TeV_AVE_2_BX2808" with N = 3 MinBias; reweight to F2 at analysis level | campaign default |

---

## 3. Signal model and assumptions

### 3.1 Cross section

For one proton side and one xi slice [xi_lo, xi_hi] the generator computes

    sigma_slice = S2 * Phi_slice * Int dM sigma_hat(M) * Int dln(beta) [beta g_P(beta, mu^2)] [x g_p(x, mu^2)] * (Jacobian),
    Phi_slice   = Int_{xi_lo}^{xi_hi} dx_P Int_{|t|<1} dt f_P(x_P, t),       f_P(x_P, t) = A e^{B t} / x_P^{2 alpha(t) - 1},
    M^2 = beta * x_P * x * s,   alpha(t) = alpha(0) + alpha' t,

with g_P the gluon density of the Pomeron (C1/C2), g_p the gluon density of the proton (C4) and mu the factorisation scale (C5).
The printed `sigma(slice)` is summed over both proton sides when `orient=both`.

### 3.2 Assumptions

| ID | Assumption | Consequence / how it can be tested |
|---|---|---|
| A1 | Diffractive factorisation with a gap-survival factor (C6) that multiplies the cross section | S2 is an overall normalisation if constant; Pythia's dynamic model gave S2 ~ 0.03, flat in x_P, M and rapidity (Step 7) |
| A2 | Pomeron flux and DPDF from H1 2006 DIS fits, used beyond their measured range | H1 measured 0.0003 < x_P < 0.03; above that the flux and DPDF are extrapolations, and the Reggeon term (C3) grows to O(50-200%) of the Pomeron term at xi ~ 0.06-0.11 |
| A3 | KKMR sigma_hat(M) for gg -> instanton, valid 20-150 GeV | below 20 GeV only by extrapolation (`lowmass=1`) |
| A4 | Instanton final state: Poisson(<n_g>) gluons + one q_R qbar_L pair per flavour, isotropic in the rest frame | B3-B6 |
| A5 | One representative xi per slice (the LHE Pomeron beam energy is xi * E_p exactly) | slices must be narrow; the cross section is integrated exactly over the slice |
| A6 | The intact proton is not in the event record | xi, \|t\| (sampled from E1) and the side are stored in the truth tree; the PPS tag is applied at analysis level (Step 5-6) |
| A7 | \|t\| integrated up to 1 GeV^2 | as in the H1 fits |
| A8 | MPI and remnant of the Pomeron-proton system modelled by a pi+ beam with its own cross sections (D3), calibrated to Pythia's Pomeron-proton model (D4) | Pythia does not run MPI for an LHE Pomeron beam; the calibration was done for soft systems at low xi only (Sec. 8) |
| A9 | Events are hadronised with SCALUP = D1 and Pythia's default pTmax matching (D2) | with SCALUP = 1/rho the MPI, ISR and FSR start at ~2 GeV; changing D1/D2 changes N_ch strongly (Step 7) |
| A10 | Pileup and HF noise come from data or from the CMS detector simulation, not from the generator | Step 4 (simulation) or overlay of data crossings |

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
Replace every `<...>` with your choice from Section 2.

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

### Step 2 - Pomeron beam -> pi+ stand-in (needed for MPI, assumption A8)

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
