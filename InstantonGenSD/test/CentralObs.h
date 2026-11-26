#ifndef CENTRALOBS_H
#define CENTRALOBS_H

// Event observables for a gap + central-activity selection, shared by pythiaCheck (signal) and pythiaMB
// (minimum-bias background), so both use identical definitions. Particle level, visible final state.
// sgn = +1: gap side at -eta (SD-); sgn = -1: mirror the event (gap side at +eta).

#include "Pythia8/Pythia.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <utility>
#include <vector>

struct CentralObs {
  bool hf1 = true, hf4 = true, hfOut4 = true;  // gap-side HF (-5.2<eta<-3.0) empty: no particle with E > 1 / 4 GeV;
                                               // outer HF (-5.2<eta<-4.0) empty with E > 4 GeV
  double etaGapMost = 99;                      // most gap-ward visible particle (|eta| < 5.2 considered)
  int nch05 = 0, nch03 = 0;                    // charged, |eta| < 2.4, pT > 0.5 / 0.3 GeV
  double sumPt05 = 0, maxPt = 0, st = 0;       // charged, |eta| < 2.4, pT > 0.5: sum pT, max pT, transverse sphericity
  double sumEtCal = 0;                         // all visible, |eta| < 3.0, E sin(theta)
  int nch10 = 0;                               // charged, |eta| < 2.4, pT > 1.0 GeV
  double meanEta = 0;                          // mean eta of charged, |eta| < 2.4, pT > 0.5 (SD- convention)
  // rapidity localisation of the charged tracks (pT > 0.5, |eta| < 2.4):
  double etaRMS = 0, etaRMSpt = 0;             // RMS of track eta, unweighted and pT-weighted
  int nWin1 = 0, nWin2 = 0;                    // max number of tracks in any eta window of width 1 / 2
  double sptWin1 = 0, sptWin2 = 0;             // max sum pT in any eta window of width 1 / 2
  // heavy flavour / displaced tracks (fillDisplaced): truth counts and smeared transverse impact parameter d0
  int nCharm = 0, nV0 = 0, nTrkC = 0;          // charm hadrons (any |eta|), K0S + Lambda produced, tracks (pT>0.5,|eta|<2.4) from charm
  int nDispC = 0, nDispL = 0;                  // tracks with |d0|/sigma > 3 and |d0| < 0.5 mm (charm-like) / |d0| > 0.5 mm (long-lived)

  void fill(const Pythia8::Event& ev, int sgn) {
    double sxx = 0, sxy = 0, syy = 0;
    std::vector<std::pair<double, double>> trk;   // (eta, pT)
    for (int j = 0; j < ev.size(); j++) {
      const Pythia8::Particle& p = ev[j];
      if (!p.isFinal() || !p.isVisible() || p.pT() < 1e-6) continue;
      double eta = sgn * p.eta();
      if (std::abs(eta) < 5.2) etaGapMost = std::min(etaGapMost, eta);
      if (eta > -5.2 && eta < -3.0) { if (p.e() > 1) hf1 = false; if (p.e() > 4) hf4 = false; }
      if (eta > -5.2 && eta < -4.0 && p.e() > 4) hfOut4 = false;
      if (std::abs(eta) < 3.0) sumEtCal += p.e() * p.pT() / p.pAbs();
      if (!p.isCharged() || std::abs(eta) > 2.4) continue;
      if (p.pT() > 0.3) nch03++;
      if (p.pT() > 0.5) {
        nch05++; sumPt05 += p.pT(); maxPt = std::max(maxPt, p.pT()); meanEta += eta;
        trk.push_back({eta, p.pT()});
        if (p.pT() > 1.0) nch10++;
        sxx += p.px() * p.px(); sxy += p.px() * p.py(); syy += p.py() * p.py();
      }
    }
    if (nch05 > 0) meanEta /= nch05;
    if (nch05 > 1) {
      double e2 = 0, ew = 0, e2w = 0;
      for (auto& t : trk) { e2 += t.first * t.first; ew += t.second * t.first; e2w += t.second * t.first * t.first; }
      etaRMS = std::sqrt(std::max(0.0, e2 / nch05 - meanEta * meanEta));
      double mw = ew / sumPt05;
      etaRMSpt = std::sqrt(std::max(0.0, e2w / sumPt05 - mw * mw));
    }
    std::sort(trk.begin(), trk.end());
    for (size_t a = 0; a < trk.size(); a++) {          // windows starting at each track
      int n1 = 0, n2 = 0; double s1 = 0, s2 = 0;
      for (size_t c = a; c < trk.size() && trk[c].first - trk[a].first <= 2.0; c++) {
        n2++; s2 += trk[c].second;
        if (trk[c].first - trk[a].first <= 1.0) { n1++; s1 += trk[c].second; }
      }
      nWin1 = std::max(nWin1, n1); nWin2 = std::max(nWin2, n2);
      sptWin1 = std::max(sptWin1, s1); sptWin2 = std::max(sptWin2, s2);
    }
    double tr = sxx + syy, det = sxx * syy - sxy * sxy;
    st = tr > 0 ? 2 * 0.5 * (tr - std::sqrt(std::max(0.0, tr * tr - 4 * det))) / tr : 0;
  }
  // Truth heavy-flavour counts and displaced tracks with a CMS-like reconstruction model.
  // d0 = (x_prod p_y - y_prod p_x) / pT, straight line, true primary vertex at the origin.
  // Resolution: CMS-DP-2020-032 (2017 Phase-1 pixel, unbiased collision data, w.r.t. the beam spot, beam width subtracted),
  //   sigma_trk(pT, eta) = (16 + 47 / pT^0.95) / 1.07 * f(|eta|) [um]: reproduces the |eta|<1.4 curve (105 um at 0.5 GeV,
  //   63 um at 1 GeV, 42 at 2, 20 at 10 GeV); f from the eta dependence (1.0 at 0, 1.14 at 1.0, 1.50 at 2.0, 2.07 at 2.45).
  //   Reference point = beam spot: the event's primary vertex is displaced by a Gaussian 13 um in x and y (beam width).
  //   Core Gaussian; "tail" variant: 5% of tracks smeared with 3 sigma (multiple-scattering tails, ASSUMED).
  // Tracking efficiency (ASSUMED): 0.92 for |eta| < 1.5, 0.85 otherwise; x0.6 for production radius 1-10 cm, x0.2 beyond.
  static double etaFactor(double ae) {
    static const double E[7] = {0.0, 0.5, 1.0, 1.5, 2.0, 2.45, 2.6}, F[7] = {1.00, 1.07, 1.14, 1.31, 1.50, 2.07, 2.30};
    for (int i = 0; i < 6; i++) if (ae <= E[i + 1]) return F[i] + (F[i + 1] - F[i]) * (ae - E[i]) / (E[i + 1] - E[i]);
    return F[6];
  }
  static double sigmaD0(double pT, double eta) {                    // mm
    return 1e-3 * (16.0 + 47.0 / std::pow(pT, 0.95)) / 1.07 * etaFactor(std::abs(eta));
  }
  int nDispCtail = 0;                          // as nDispC with the non-Gaussian tail variant
  void fillDisplaced(const Pythia8::Event& ev, int sgn, Pythia8::Rndm& rndm) {
    const double beam = 0.013;                 // mm
    double xb = beam * rndm.gauss(), yb = beam * rndm.gauss();   // true vertex - beam spot
    for (int j = 0; j < ev.size(); j++) {
      const Pythia8::Particle& p = ev[j];
      int a = p.idAbs();
      if (p.isHadron() && ((a / 100) % 10 == 4 || (a / 1000) % 10 == 4)) {
        bool last = true;                      // count each charm hadron once (last in its decay chain)
        for (int d : p.daughterList()) { int b2 = ev[d].idAbs(); if (ev[d].isHadron() && ((b2 / 100) % 10 == 4 || (b2 / 1000) % 10 == 4)) last = false; }
        if (last) nCharm++;
      }
      if (a == 310 || a == 3122) nV0++;
      double eta = sgn * p.eta();
      if (!p.isFinal() || !p.isCharged() || p.pT() < 0.5 || std::abs(eta) > 2.4) continue;
      double r = std::sqrt(p.xProd() * p.xProd() + p.yProd() * p.yProd());
      double eff = (std::abs(eta) < 1.5 ? 0.92 : 0.85) * (r > 100 ? 0.2 : (r > 10 ? 0.6 : 1.0));
      if (rndm.flat() > eff) continue;
      bool fromC = false;
      for (int m = p.mother1(); m > 0; m = ev[m].mother1()) {
        int b2 = ev[m].idAbs();
        if (ev[m].isHadron() && ((b2 / 100) % 10 == 4 || (b2 / 1000) % 10 == 4)) { fromC = true; break; }
        if (ev[m].statusAbs() < 80) break;     // reached the parton level / hadronisation
      }
      if (fromC) nTrkC++;
      double d0 = ((p.xProd() + xb) * p.py() - (p.yProd() + yb) * p.px()) / p.pT();   // w.r.t. the beam spot
      double st = sigmaD0(p.pT(), eta), sig = std::sqrt(st * st + beam * beam);
      double g = rndm.gauss();
      double d0c = d0 + st * g;                                    // Gaussian core
      double d0t = d0 + st * g * (rndm.flat() < 0.05 ? 3.0 : 1.0); // with tails
      if (std::abs(d0c) / sig > 3) { if (std::abs(d0c) < 0.5) nDispC++; else nDispL++; }
      if (std::abs(d0t) / sig > 3 && std::abs(d0t) < 0.5) nDispCtail++;
    }
  }
  // columns: hf1 hf4 hfOut4 etaGapMost nch05 nch03 sumPt05 maxPt st sumEtCal nch10 meanEta
  //          etaRMS etaRMSpt nWin1 nWin2 sptWin1 sptWin2 nCharm nV0 nTrkC nDispC nDispL nDispCtail
  void print(FILE* f) const {
    fprintf(f, "%d %d %d %.2f %d %d %.3f %.3f %.4f %.3f %d %.3f %.3f %.3f %d %d %.3f %.3f %d %d %d %d %d %d", hf1, hf4, hfOut4,
            etaGapMost, nch05, nch03, sumPt05, maxPt, st, sumEtCal, nch10, meanEta, etaRMS, etaRMSpt, nWin1, nWin2, sptWin1, sptWin2,
            nCharm, nV0, nTrkC, nDispC, nDispL, nDispCtail);
  }
};

#endif
