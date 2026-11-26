// Standalone Pythia 8 check of an InstantonGenSD LHE file (beams 2212 + 990):
//  - does Pythia initialise with a Pomeron (990) LHE beam, and hadronise without errors?
//  - is the rapidity gap preserved (no particles beyond the Pomeron-remnant edge)?
//  - paper-level observables: N_ch(pT>0.5, 0<eta<2), sum E_T, max track pT.
// Usage: pythiaCheck file.lhe [nEvents=1000] [mpi=0|1] [pomset=4] [decayAll=0|1] [tune=0|1] [dump.txt]
// dump.txt: one line per event with N_ch > 20 and sum pT > 15 GeV (0<eta<2, charged, pT>0.5), columns
//   nch sumPt sumEt maxPt(0<eta<2) maxPt(-2<eta<2) S_T  j1pT j1eta j2pT j2eta
//   (S_T = 2 l2/(l1+l2) of sum p^a p^b, KKMR eq. 8; j1/j2 = leading anti-kT R=0.4 jets of all visible
//    final-state particles, |eta| < 5, pT > 3 GeV, in the lab frame and SD- convention; 0 if absent)
// With an 8th argument "all", the dump instead has one line per event (any selection), columns
//   M y_inst  hf1 hf4 hfOut4 etaGapMost nch05 nch03 sumPt05 maxPt st sumEtCal   (see test/CentralObs.h)
// with M, y_inst from the hard process (SD- convention).
// Arguments after the 8th are extra Pythia settings ("Key = value").
// Pomeron-proton MPI for the signal: relabel the 990 beam in the LHE init line as a pi+ (211) and run with mpi = 1 and
//   "SigmaTotal:mode = 0" "SigmaDiffractive:mode = 0" "SigmaTotal:sigmaTot = 26" "SigmaTotal:sigmaEl = 1"
//   "SigmaTotal:sigmaXB = 0" "SigmaTotal:sigmaAX = 0" "SigmaTotal:sigmaXX = 0" "SigmaTotal:sigmaAXB = 0"
// (sigma_ND = 25 mb reproduces N_ch of Pythia's Pomeron-proton systems at sigmaRefPomP = 7 mb; validation/mpi/piCal).
// so that both KKMR selections (Figs. 3-4: no pT>2 in 0<eta<2 | no pT>2.5 in -2<eta<2) can be histogrammed.
// tune=0: approximate CMS CP5 (NNPDF3.1 NNLO); tune=1: Pythia defaults (Monash). Pomeron: PDF:PomSet (H1 Fit B NLO = 4).
// The gap is assumed on the side opposite to a 990 beam A (also for plain 2212+2212 test files: gap at -eta).

#include "Pythia8/Pythia.h"
#include "CentralObs.h"

#include <cmath>
#include <cstdio>
#include <string>
#include <fstream>
#include <sstream>

using namespace Pythia8;

int main(int argc, char** argv)
{
  if (argc < 2) { printf("Usage: pythiaCheck file.lhe [nEvents=1000] [mpi=0|1] [pomset=4] [decayAll=0|1] [tune=0|1] [dump.txt]\n"); return 1; }
  std::string lhe = argv[1];
  int nEv = argc > 2 ? atoi(argv[2]) : 1000;
  int mpi = argc > 3 ? atoi(argv[3]) : 0;
  int pomset = argc > 4 ? atoi(argv[4]) : 4;
  int decayAll = argc > 5 ? atoi(argv[5]) : 0;   // 1: also decay K0S, Lambda, ... (Pythia default)
  int tune = argc > 6 ? atoi(argv[6]) : 0;       // 0: CP5-like, 1: Pythia default (Monash)
  FILE* dump = argc > 7 ? fopen(argv[7], "w") : nullptr;
  bool dumpAll = argc > 8 && std::string(argv[8]) == "all";

  Pythia py;
  py.readString("Beams:frameType = 4");
  py.readString("Beams:LHEF = " + lhe);
  py.readString("Next:numberCount = 0");
  if (tune == 0) {
    // CP5-like (CMS GEN-17-001)
    py.readString("Tune:pp = 14");
    py.readString("Tune:ee = 7");
    py.readString("PDF:pSet = LHAPDF6:NNPDF31_nnlo_as_0118");
    py.readString("MultipartonInteractions:ecmPow = 0.03344");
    py.readString("MultipartonInteractions:bProfile = 2");
    py.readString("MultipartonInteractions:pT0Ref = 1.41");
    py.readString("MultipartonInteractions:coreRadius = 0.7634");
    py.readString("MultipartonInteractions:coreFraction = 0.63");
    py.readString("ColourReconnection:range = 5.176");
    py.readString("SigmaTotal:zeroAXB = off");
    py.readString("SpaceShower:alphaSorder = 2");
    py.readString("SpaceShower:alphaSvalue = 0.118");
    py.readString("TimeShower:alphaSorder = 2");
    py.readString("TimeShower:alphaSvalue = 0.118");
    py.readString("MultipartonInteractions:alphaSorder = 2");
    py.readString("MultipartonInteractions:alphaSvalue = 0.118");
  }
  // Pomeron beam
  py.readString("PDF:PomSet = " + std::to_string(pomset));
  py.readString(std::string("PartonLevel:MPI = ") + (mpi ? "on" : "off"));
  // NOTE: with a 990 (Pomeron) LHE beam, MPI on fails in Pythia 8.312:
  //   "MultipartonInteractions::init: no total cross section" (SigmaTotal:mode = 0 own values do not help).
  // MPI inside the Pomeron-proton system therefore needs the pion stand-in beam (design option B).
  // K0S and Lambda stable, as left to Geant4 in CMS
  if (!decayAll) {
    py.readString("ParticleDecays:limitTau0 = on");
    py.readString("ParticleDecays:tau0Max = 10");
  }

  SlowJet jets(-1, 0.4, 3.0, 5.0, 2, 1);   // anti-kT, R = 0.4, pT > 3 GeV, |eta| < 5, visible particles
  for (int i = 9; i < argc; i++) {
    if (!py.readString(argv[i])) { printf("RESULT: bad setting '%s'\n", argv[i]); return 3; }
    printf("extra setting: %s\n", argv[i]);
  }
  if (!py.init()) { printf("RESULT: Pythia init FAILED\n"); return 2; }

  // Lab-frame beam energies from the LHE init block (py.info.eA/eB are CM-frame values).
  double eA = 0, eB = 0;
  {
    std::ifstream in(lhe); std::string line; bool inInit = false;
    while (std::getline(in, line)) {
      if (line.find("<init>") != std::string::npos) { inInit = true; continue; }
      if (inInit) { std::istringstream ss(line); int a, b; ss >> a >> b >> eA >> eB; break; }
    }
  }
  int idA = py.info.idA(), idB = py.info.idB();
  bool gapMinus = !(idA == 990 || std::abs(idA) == 211);   // Pomeron (or its pi stand-in) beam on side A: gap at +eta
  double Ep = gapMinus ? eA : eB, EPom = gapMinus ? eB : eA;
  double xP = EPom / Ep, yBeam = std::log(2.0 * Ep / 0.938272);
  double etaEdge = -yBeam + std::log(1.0 / xP);   // gap edge on the Pomeron side (SD- convention)
  printf("beams: %d (%.1f GeV) + %d (%.2f GeV) [lab], x_P = %.3e, expected Pomeron-side edge eta ~ %.2f\n",
         idA, eA, idB, eB, xP, etaEdge);

  long nNch = 0, nNchEt = 0, nEt = 0, nCutHF = 0, nCutHFout = 0, nPaperET = 0;
  long nOK = 0, nFail = 0, nHFempty = 0, nHFouterEmpty = 0, nBeyondEdge = 0, nPaperCuts = 0;
  double sumEtaGapMost = 0, sumNch = 0;
  for (int i = 0; i < nEv; i++) {
    if (!py.next()) { if (py.info.atEndOfFile()) break; nFail++; continue; }
    nOK++;
    double etaGapMost = 99;   // most gap-ward visible particle, in SD- convention
    bool hf = false, hfOuter = false, beyond = false, highPt = false;
    int nch = 0; double sumEt = 0, sumEtTrue = 0, maxPt02 = 0, maxPt22 = 0, sxx = 0, sxy = 0, syy = 0;
    for (int j = 0; j < py.event.size(); j++) {
      const Particle& p = py.event[j];
      if (!p.isFinal() || !p.isVisible()) continue;
      if (p.pT() < 1e-6) continue;
      double eta = gapMinus ? p.eta() : -p.eta();   // mirror SD+ to SD- convention
      etaGapMost = std::min(etaGapMost, eta);
      if (eta > -5.2 && eta < -3.0 && p.e() > 1.0) hf = true;      // crude HF- activity (E > 1 GeV)
      if (eta > -5.2 && eta < -4.0 && p.e() > 1.0) hfOuter = true;
      if (p.isCharged() && std::abs(eta) < 2) maxPt22 = std::max(maxPt22, p.pT());
      if (eta < etaEdge - 1.0) beyond = true;
      if (p.isCharged() && p.pT() > 0.5 && eta > 0 && eta < 2) {
        nch++; sumEt += p.pT(); sumEtTrue += p.e() * p.pT() / p.pAbs();
        maxPt02 = std::max(maxPt02, p.pT());
        sxx += p.px() * p.px(); sxy += p.px() * p.py(); syy += p.py() * p.py();
        if (p.pT() > 2.0) highPt = true;
      }
    }
    sumEtaGapMost += etaGapMost; sumNch += nch;
    if (dump && dumpAll) {
      Vec4 pin = py.process[3].p() + py.process[4].p();
      CentralObs o; o.fill(py.event, gapMinus ? +1 : -1); o.fillDisplaced(py.event, gapMinus ? +1 : -1, py.rndm);
      fprintf(dump, "%.3f %+.3f ", pin.mCalc(), (gapMinus ? 1 : -1) * pin.rap());
      o.print(dump); fprintf(dump, "\n");
    } else if (dump && nch > 20 && sumEt > 15) {
      double tr = sxx + syy, det = sxx * syy - sxy * sxy;
      double l2 = 0.5 * (tr - std::sqrt(std::max(0.0, tr * tr - 4 * det)));
      jets.analyze(py.event);
      double j[4] = {0, 0, 0, 0};
      for (int k = 0; k < std::min(2, jets.sizeJet()); k++) {
        j[2 * k] = jets.pT(k); j[2 * k + 1] = gapMinus ? jets.p(k).eta() : -jets.p(k).eta();
      }
      fprintf(dump, "%d %.3f %.3f %.3f %.3f %.4f %.2f %.2f %.2f %.2f\n", nch, sumEt, sumEtTrue, maxPt02, maxPt22,
              2 * l2 / tr, j[0], j[1], j[2], j[3]);
    }
    if (!hf) nHFempty++;
    if (!hfOuter) nHFouterEmpty++;
    if (beyond) nBeyondEdge++;
    if (nch > 20) nNch++;
    if (sumEt > 15) nEt++;
    if (nch > 20 && sumEt > 15) nNchEt++;
    if (nch > 20 && sumEtTrue > 15 && !highPt) nPaperET++;
    if (nch > 20 && sumEt > 15 && !highPt) {
      nPaperCuts++;
      if (!hf) nCutHF++;
      if (!hfOuter) nCutHFout++;
    }
  }
  py.stat();
  if (dump) fclose(dump);
  printf("RESULT: events OK %ld, failed %ld, MPI %s, tune %s, decays %s\n", nOK, nFail, mpi ? "on" : "off",
         tune ? "Monash" : "CP5", decayAll ? "all" : "K0S/Lambda stable");
  printf("RESULT: <eta of most gap-ward visible particle> = %.2f (expected edge ~ %.2f)\n", sumEtaGapMost / nOK, etaEdge);
  printf("RESULT: fraction with a visible particle more than 1 unit beyond the edge: %.4f\n", double(nBeyondEdge) / nOK);
  printf("RESULT: fraction with HF(-5.2<eta<-3.0, E>1 GeV) empty: %.3f ; outer HF (-5.2<eta<-4.0) empty: %.3f\n",
         double(nHFempty) / nOK, double(nHFouterEmpty) / nOK);
  printf("RESULT: <N_ch(pT>0.5, 0<eta<2)> = %.1f\n", sumNch / nOK);
  printf("RESULT: cut flow (charged, pT>0.5, 0<eta<2): N_ch>20: %ld ; sum pT>15: %ld ; both: %ld ; + no pT>2: %ld  (of %ld)\n",
         nNch, nEt, nNchEt, nPaperCuts, nOK);
  printf("RESULT: paper cuts + HF empty: %ld ; paper cuts + outer HF empty: %ld\n", nCutHF, nCutHFout);
  printf("RESULT: paper cuts with sum E_T (E sin theta) instead of sum pT: %ld\n", nPaperET);
  return 0;
}
