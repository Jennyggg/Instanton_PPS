# InstantonGenSD

Parton-level generator for QCD instantons in single-diffractive pp collisions,
p p → p + [gap] + X, with the instanton produced in g(Pomeron) + g(proton) fusion.
It is derived from `InstantonGEN`, the non-diffractive generator: the RAMBO phase space,
the q q̄ + n_g g configuration and the colour assignment are reused.
Design: `../instanton_sd_signal_simulation.md`.

## Build and run

```bash
source setup.sh          # LCG_106 view: gcc 13, ROOT 6.32, LHAPDF 6.5.3, Pythia 8.312
make                     # builds InstantonGenSD and test/pythiaCheck
./InstantonGenSD xP=0.003 dlnxP=1 Mmin=20 Mmax=60 nev=10000 out=slice_0p003
#   -> slice_0p003_minus.lhe, slice_0p003_plus.lhe, slice_0p003.root (gap on either side, the default)
./InstantonGenSD            # prints all options
```

For an x_P range, `./runSlices.sh xPmin xPmax nSlices [key=value ...]` runs equal slices in ln x_P and
sums the cross sections. With `validate=1` it computes cross sections only; otherwise it writes one
LHE/ROOT pair per slice, and the slices are combined with weight σ_i/N_i.

One run is one x_P slice (`xPlo= xPhi=`, or `xP= dlnxP=`). The output is LHEF 3.0 plus `<out>.root`:
tree `events` holds the per-event truth and partons (`side` = −1 for SD−, +1 for SD+), and tree `run`
holds the slice cross section and the alternative-weight cross sections.

**Gap on either side (default, `orient=both`).** The pp single-diffractive cross section counts the
intact proton on either side, so it is 2 × one side. An LHE file has fixed beams, so events alternate
between `<out>_minus.lhe` (beams 2212 + 990) and `<out>_plus.lhe` (990 + 2212). The XSECUP of each file is
its own side's cross section, so normalising each file to its XSECUP and adding the two gives the pp total.
The printed `sigma(slice)` and `run.sigma` are the total over both sides; `run.sigmaPerSide` is one side,
and `run.nSides` = 2. In the ROOT tree, normalise unweighted events with `run.sigma / run.nAcc`.
`orient=minus` or `orient=plus` gives one side only, written to `<out>.lhe`; KKMR's numbers are one side.

## Physics

```
sigma_slice = S2 * Phi * ∫ dβ dx g_P(β, μ²) g_p(x, μ²) σ̂(M² = β x x_P s)
Phi         = ∫_slice dx_P ∫ dt f_P/p(x_P, t)
weight      = S2 * Phi * Σ̂ * (2/M) * ln(1/τ) * [β g_P(β)] * [x g_p(x)],   τ = M²/(x_P s),  Σ̂ = ∫ σ̂ dM
```

Sampling: M is drawn from σ̂(M), ln β uniformly in [ln τ, 0], and x = τ/β. The mean weight over
all trials is the slice cross section, which is written to XSECUP at the end of the run.

| Ingredient | Nominal | Source |
|---|---|---|
| σ̂(M), 1/ρ, α_s, ⟨n_g⟩ | KKMR Table 1, 20–150 GeV; ln σ̂ interpolated linearly | arXiv:2104.01861 |
| Pomeron flux | H1 2006 Fit B: α₀ = 1.111, α′ = 0.06, B = 5.5, x_P·∫f dt = 1 at x_P = 0.003, \|t\| < 1 GeV² | hep-ex/0606004 |
| Pomeron gluon | Pythia `PDF:PomSet = 4` (H1 Fit B NLO), `PomRescale = 1` | Pythia 8 |
| Proton gluon | NNPDF31_nnlo_as_0118 (LHAPDF 303600), the CP5 PDF | LHAPDF |
| PDF scale | 1/ρ(M) for both gluons (`scale=rho`) | KKMR footnote 7 |
| SCALUP | 1/ρ(M) (`shower=rho`) | KKMR Sec. 5.2 |

Alternative weights (`<rwgt>`, and `weightAlt` in the tree) give exact parton-level reweighting:
1. the other H1 fit (flux and DPDF together);
2. and 3. the two other PDF-scale choices (`virt`: Q₁ = 2 GeV on the Pomeron side and Q₂ = 1 GeV on the
   proton side; `mass`: μ = M).

### Kinematics and LHE beams
- **x_P is discretised.** Every event of a slice uses x_P = √(xPlo·xPhi), so the LHE Pomeron beam
  energy x_P·E_p is exact. The flux Φ is integrated exactly over the slice. Check the binning by
  halving the slice width.
- **SD− (`_minus` file, or `orient=minus`):** beam 1 = 2212 (+z, E_p), beam 2 = 990 (−z, x_P·E_p);
  the gap and the intact proton are at −η.
- **SD+ (`_plus` file, or `orient=plus`):** the mirror image of SD−. `test/pythiaCheck` mirrors η for
  SD+ files, so its cuts are always defined relative to the gap side (checked: both files give the same
  gap edge and N_ch).
- **The intact proton is not written to the LHE.** Its |t| is sampled from the flux for truth only;
  it lies outside the detector acceptance, and its pT recoil (≈ 0.45 GeV) is neglected.
- **Each event has a truth comment line:** `# xP |t| beta x M y_inst 1/rho n_g`.

## Validation (2026-11-19)

1. **Closure.** `validate=1` compares the MC cross section with an independent quadrature over
   (ln β, ln x), which does not use the generator's Jacobian, Richardson-extrapolated in the grid size.
   Results: 14 TeV, x_P = 0.003, Δln x_P = 1, M = 20–150 GeV, Fit B, S² = 0.1:
   MC/quadrature − 1 = 0.0000 ± 0.0010. At 13 TeV, M = 20–60 GeV, agreement is within 0.1% for all
   three scale choices.
2. **Slice cross section in the KKMR setup** (14 TeV, x_P = 0.003, Δln x_P = 1, M > 20 GeV, S² = 0.1,
   μ = 1/ρ): **0.66 μb**. KKMR footnote 7 quotes 1.72 μb, but does not state the x_P range; integrating
   x_P from about 7e-4 to 0.01 would give that value. **Not yet understood.**
3. **Pythia 8.312 with the 990 LHE beam** (`test/pythiaCheck`):
   - initialises and hadronises 20k/20k events without errors (MPI off);
   - gap preserved: the mean most gap-ward visible particle is at η = −3.58, against the expected edge
     −y_beam + ln(1/x_P) = −3.80;
   - **MPI on fails** (`MultipartonInteractions::init: no total cross section`): Pythia has no
     Pomeron–proton σ_tot. MPI inside the P–p system needs the π stand-in beam (design option B).
4. **KKMR cuts** (N_ch > 20, Σp_T > 15 GeV, no track with p_T > 2 GeV, 0 < η < 2): 4 of 20000 events
   pass, giving ≈ 0.13 nb against the paper's ≈ 1 nb. This also is **not yet understood**. Together
   with item 2 it is about a factor of 8; the candidates are the normalisation, the colour flow and
   the hadronisation settings.

## Assumptions compared with KKMR (checked 2026-11-22)

All numbers are at 14 TeV, x_P = 0.003 with Δln x_P = 1, S² = 0.1 (the KKMR setup), and are for **one
side** (`orient=minus`), because KKMR's study is one-sided: Sec. 6 uses "the leading proton … which has
the negative rapidity" (footnote 10), and the window 0 < η < 2 is shifted away from that gap. For a pp
measurement that accepts a gap on either side (with the η window mirrored), multiply by 2. "After cuts" means
KKMR's cuts: N_ch > 20, Σ > 15 GeV, no track above 2 GeV, charged tracks with p_T > 0.5 GeV, 0 < η < 2.

| Item | KKMR (as written) | InstantonGenSD | Effect on σ (M>20 / M>45) or on σ after cuts |
|---|---|---|---|
| σ̂(M), ⟨n_g⟩, 1/ρ | Table 1 | same table | — |
| σ̂ between nodes | not stated (KKS/SHERPA: linear) | linear in ln σ̂ | linear: +5% / +11% |
| above 150 GeV | use KMS 2010.02287 | cut at 150 GeV | < 1% after cuts |
| proton PDF | NNPDF3.1luxQED NNLO | NNPDF3.1 NNLO | luxQED: −0.4% / −1% |
| Pomeron PDF | H1 Fit B, evolved with QCDNUM | Pythia H1 Fit B NLO grid (equals the H1 Q0² parametrisation to ~1%) | Fit B LO: +13% / −3%; Fit A: −14% / +2% |
| PDF scale | Eq. 18 + footnote 4: Q1 = 2 GeV (Pomeron), Q2 = 1 GeV (proton); footnote 7: 1/⟨ρ⟩ | 1/ρ | (2, 1) GeV: ×0.39 / ×0.32; μ = M: ×3.3 / ×1.07 |
| x_P | fixed 0.003, × Δln x_P = 1 | slice [0.0018, 0.005], Φ = 1.0017 | — |
| S² | 0.1 | 0.1 (`S2=`) | — |
| final state | N_f = 4, RAMBO, n_g distribution not stated | N_f = 4, RAMBO, Poisson n_g | — |
| colour flow | not stated | random incl. incoming gluons | colour singlet: 101 vs 94 pb |
| signal beams in Pythia | not stated | 2212 + 990 | pp beams: 82 vs 94 pb |
| shower / MPI | Pythia 8, SCALUP = 1/⟨ρ⟩, MPI off | Pythia 8.312, SCALUP = 1/ρ, MPI off | — |
| tune | not stated (Pythia default = Monash) | CP5-like | Monash: 88 vs 87 pb (L); 186 vs 181 pb (R) |
| long-lived decays | not stated (Pythia default: everything decays) | cτ > 10 mm stable (K0S, Λ, Σ±, Ξ, Ω), as in CMS `Pythia8CommonSettings` (`tau0Max = 10`); Geant4 decays them in CMS | all decayed: 153 vs 87 pb (L); 304 vs 181 pb (R) |
| Σ in the cut | "E_T of charged secondaries" | Σ p_T | E sin θ: no change |

Results:
- After cuts (selection L below): **87 ± 4 pb** nominal, and **171 ± 6 pb** in the closest match to the
  paper (Monash, all hadrons decayed), from 200k events per M bin. The text's "~1 nb" is selection R;
  for selection L the paper's histograms give 0.60 nb (see the next section).
- Before cuts we get 0.66 μb per side, against 1.72 μb in KKMR footnote 7. Footnote 7 does not say
  whether it counts one side or both: with both sides we get 1.32 μb (1.39 μb with linear σ̂
  interpolation), within 25% of 1.72 μb.
- Gap on either side, with the η window mirrored: 188 ± 26 pb nominal and 316 ± 36 pb in the closest match
  to the paper. The paper's ~1 nb is for one side, so this is not the like-for-like comparison.
- The remaining factor of about 3.5 after cuts (one side against one side, same selection) is not
  explained by any stated assumption. Where it sits depends on footnote 7:
  - if 1.72 μb is one side, 2.6 of the factor is already in the cross section before cuts, and 1.35
    is left for the M > 30 GeV part or the acceptance;
  - if 1.72 μb is both sides (0.86 μb per side, against our 0.66), the normalisation agrees to 1.3 and
    a factor of about 2.7 would have to come from the fraction of events passing the cuts.
  The authors need to say which, and which PDF scales and DPDF normalisation they used for the figures.

## Comparison with the paper's signal histograms (Figs. 3–4, checked 2026-11-22)

The signal and background histograms of KKMR Figs. 3 and 4 were digitized exactly from the vector PDF
(`validation/kkmr_figs/digitize_kkmr_figs.py`). They are event counts in 1 pb⁻¹ for one side,
x_P = 0.003 and Δln x_P = 1, so their sum is the cross section after cuts in pb. Both selections have
N_ch > 20 and Σ > 15 GeV (charged, p_T > 0.5 GeV, 0 < η < 2), plus:
- **L** (left panels): no charged particle with p_T > 2 GeV in 0 < η < 2;
- **R** (right panels): no charged particle with p_T > 2.5 GeV in −2 < η < 2.

| | KKMR Fig. 3 (N_ch) | KKMR Fig. 4 (S_T) | Ours, nominal (CP5, K0S/Λ stable) | Ours, paper-like (Monash, all decayed) |
|---|---|---|---|---|
| Selection L [pb] | 600 | 606 | 87 ± 4 (×6.9) | 171 ± 6 (**×3.5**) |
| Selection R [pb] | 1226 | 1245 | 181 ± 5 (×6.9) | 331 ± 7 (**×3.8**) |
| R / L | 2.04 | 2.05 | 2.08 | 1.94 |

The factor in brackets is paper/ours. Our samples are one side (`orient=minus`), 14 TeV, S² = 0.1, with
4 × 50k events in each of M = 20–30, 30–45, 45–70 and 70–150 GeV (`validation/kkmr_figs/run_acceptance.py`,
then `compare_with_kkmr.py`). After cuts, nothing comes from M < 30 GeV; 45–70 GeV gives about 2/3.

Shapes after cuts, normalised to unit area (paper-like setup against KKMR):
- N_ch, bins 21…29: ours 0.42 0.23 0.15 0.08 0.05 0.03 0.02 0.01 0.01, KKMR 0.42 0.24 0.14 0.09 0.05 0.03 0.02 0.01 0.01 (selection L);
- S_T, bins 0.3…1.0: ours 0.02 0.07 0.14 0.22 0.25 0.22 0.08, KKMR 0.01 0.07 0.13 0.22 0.27 0.22 0.08 (selection L);
- selection R agrees equally well, and so does the nominal setup within a few %.

Conclusion: the N_ch and S_T shapes and the R/L ratio match the paper to a few %, so the hadron-level
response of the events that pass is the same. The paper's numbers are a constant factor of about 3.5
higher (3.5 for L, 3.8 for R, paper-like), which points to the overall normalisation (or the M > 30 GeV
part of it) rather than to the cuts.

Tune against decays (2×2, same events, 200k per M bin, one side, pb):

| | L | R |
|---|---|---|
| CP5, cτ > 10 mm stable | 87 ± 4 | 181 ± 5 |
| CP5, all decayed | 153 ± 6 | 304 ± 7 |
| Monash, cτ > 10 mm stable | 88 ± 4 | 186 ± 5 |
| Monash, all decayed | 171 ± 6 | 331 ± 7 |

The decays add about 0.6 charged tracks per event in 0 < η < 2 (⟨N_ch⟩ 8.4 → 9.0 at M = 45–70 GeV), and
N_ch > 20 sits on a steep tail (the spectrum falls by ≈ 0.57 per track), so this gives ×1.7–1.9. The tune
changes ⟨N_ch⟩ by 0.2 and the result by ≤ 10%. For CMS, neither extreme is the reco-level answer:
K0S/Λ/hyperon daughters are displaced (βγcτ ≈ 5 cm for a 1 GeV K0S), so whether they count depends
on the track selection. A particle-level definition with primary charged particles (cτ > 1 cm)
excludes them, as does a prompt-track selection with impact-parameter cuts.

## Realistic single-diffractive background (checked 2026-11-22)

The KKMR background is hard QCD (p̂_T > 10 GeV) with MPI off. Pythia's own soft single diffraction with MPI
in the Pomeron-proton system (`test/pythiaSD`, x_P window vetoed at process level) is a much larger
background, and its size depends on the MPI model inside diffractive systems.

- **Normalisation.** CMS 7 TeV (PRD 92, 012003; one side, log10 M_Y < 0.5): dσ/dlog10ξ = 0.78 mb at
  −3.0 < log10 ξ < −2.5, i.e. **0.34 mb per unit ln ξ per side**. KKMR use 0.15 mb; Pythia (Schuler–Sjöstrand)
  gives 0.42 mb.
- **MPI in diffractive systems.** Rivet `CMS_2018_I1680318` (13 TeV, SD-enhanced = E > 5 GeV activity in
  3 < |η| < 5 on one side only; `test/pythiaRivet`, `validation/rivet13/`). CP5 underestimates the SD-enhanced
  charged p_T and leading-p_T spectra above 1.4 GeV by ≈ 40%. Scanning `Diffraction:sigmaRefPomP` with CP5
  (summed χ²/n of SD-enhanced dN/dη, p_T, leading p_T, D(p_T,min)): 5 mb 35, **7 mb 4.1**, 8.5 mb 7.7,
  10 mb (default) 16, 20 mb 50. NSD-enhanced and inelastic dN/dη are unchanged within 3%. Monash also fits
  the SD-enhanced spectra but overshoots NSD dN/dη by 8%. MBR (ε = 0.08) changes the shapes by < 4%.
- **Background, 13 TeV, x_P = 0.0018–0.005, KKMR cuts, per side, normalised to 0.34 mb**
  (`validation/sd_bkg/`): σ_PomP = 7 mb: **L 1670, R 4180 pb**; 8.5 mb: 750 / 1940 pb; 10 mb: 270 / 540 pb.
  Signal (CMS-like): 81 / 159 pb, so **S/B ≈ 0.04–0.11**. The N_ch shapes are the same as the signal; a
  transverse-sphericity cut improves S/B by at most ×2 (S_T > 0.8: signal 30%, background 15%).
- Tune / decay / energy breakdown (σ_PomP = 10 mb, cut L): CP5 13 TeV 333 pb, CP5 14 TeV 332 pb, CP5 all
  decayed 499 pb, Monash all decayed 4950 pb.
