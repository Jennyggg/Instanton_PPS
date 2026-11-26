#ifndef DIFFRACTION_H
#define DIFFRACTION_H

// Pomeron flux and diffractive gluon density (H1 2006 DPDF Fit A / Fit B).
//
// Flux: H1, EPJC 48 (2006) 715, hep-ex/0606004, Eq. (14) and Tables 2-3:
//   f(xP,t) = A exp(B t) / xP^(2 alpha(t) - 1),   alpha(t) = alpha0 + alpha' t,
//   alpha0 = 1.118 (Fit A) / 1.111 (Fit B),  alpha' = 0.06 GeV^-2,  B = 5.5 GeV^-2,
//   A fixed by  xP * Int_{-|tcut|}^{-|tmin|} f dt = 1  at xP = 0.003,
//   |tcut| = 1 GeV^2,  |tmin| = mp^2 xP^2 / (1 - xP).
// This is the same convention as Pythia's SigmaDiffractive:PomFlux = 6 (Fit A) / 7 (Fit B).
//
// Gluon in the Pomeron: taken from Pythia 8 (PDF:PomSet = 3 Fit A NLO, 4 Fit B NLO, 6 Fit B LO),
// so the parton-level weights use exactly the DPDF that Pythia uses for the Pomeron beam remnant.
// Always pair the flux and the DPDF of the same fit: H1 normalises the flux and lets the DPDF
// normalisation float (momentum sum ~0.5), so PDF:PomRescale is kept at 1.

#include <memory>
#include <string>

namespace Pythia8 { class Pythia; class PDF; }

class PomeronFlux {
public:
  explicit PomeronFlux(char fit);                     // 'A' or 'B'
  double tIntegrated(double xP) const;                // f(xP) = Int dt f(xP,t)   [per unit xP]
  double sliceIntegral(double xlo, double xhi) const; // Phi = Int_xlo^xhi f(xP) dxP
  double slope(double xP) const;                      // b = B + 2 alpha' ln(1/xP)  [GeV^-2]
  double absTMin(double xP) const;
  double sampleAbsT(double xP, double u) const;       // |t| from exp(-b|t|) on [|tmin|, |tcut|]
  char   fit() const { return fitName; }
  double alpha0, alphaPrime, B, tcut;

private:
  double unnormalised(double xP) const;
  double norm;
  char   fitName;
};

class PomeronGluon {
public:
  // pomSet: Pythia PDF:PomSet (3 = H1 Fit A NLO, 4 = H1 Fit B NLO, 6 = H1 Fit B LO, 12-15 = GKG18).
  explicit PomeronGluon(int pomSet);
  ~PomeronGluon();
  double betaG(double beta, double Q2) const;         // beta * g_P(beta, Q2)
  int pomSet() const { return set; }

private:
  std::unique_ptr<Pythia8::Pythia> pythia;            // owns the settings the PDF object was built from
  std::shared_ptr<Pythia8::PDF> pdf;
  int set;
};

// Default flux and Pythia PomSet belonging to a fit letter.
int pomSetForFit(char fit);

#endif
