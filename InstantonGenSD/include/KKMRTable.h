#ifndef KKMRTABLE_H
#define KKMRTABLE_H

// Parton-level instanton inputs for gg -> I from
//   V.A. Khoze, V.V. Khoze, D.L. Milne, M.G. Ryskin, PRD 104 (2021) 054013, arXiv:2104.01861, Table 1.
// Includes the gluon-virtuality form factor exp(-Q(rho+rhobar)), Q = Q1 + Q2 = 2 + 1 GeV
// (Pomeron-side and proton-side gluon), and alpha_s(m_tau) = 0.32 frozen at 0.35 below 1/rho = 1.45 GeV.
// Valid 20-150 GeV; above 150 GeV the paper says to use its Ref. [15] = Khoze, Milne, Spannowsky,
// arXiv:2010.02287, Table 1 (not included here). The tables do not join at 150 GeV:
// KMS gives sigma_hat = 53.1 pb, <n_g> = 12.22 there, KKMR 30.1 pb, 13.45.

#include <vector>

namespace kkmr {
  constexpr int LEN = 16;
  constexpr double E[LEN]      = {20, 25, 30, 35, 40, 50, 60, 70, 80, 90, 100, 110, 120, 130, 140, 150};      // GeV
  constexpr double XS[LEN]     = {2.01e6, 9.49e5, 4.64e5, 2.32e5, 1.25e5, 3.89e4, 1.38e4, 5.45e3,
                                  2.36e3, 1.08e3, 5.44e2, 2.79e2, 1.53e2, 8.56e1, 4.99e1, 3.01e1};       // pb
  constexpr double INVRHO[LEN] = {1.69, 1.98, 2.27, 2.52, 2.84, 3.38, 3.87, 4.33,
                                  4.85, 5.24, 5.82, 6.21, 6.71, 7.13, 7.57, 8.00};                       // GeV
  constexpr double ALPHAS[LEN] = {0.327, 0.306, 0.290, 0.279, 0.267, 0.251, 0.241, 0.232,
                                  0.224, 0.219, 0.213, 0.209, 0.205, 0.201, 0.198, 0.195};
  constexpr double NG[LEN]     = {7.81, 8.58, 9.07, 9.61, 9.67, 10.56, 10.89, 11.38,
                                  11.67, 12.31, 12.10, 12.62, 12.77, 13.04, 13.25, 13.45};

  // EXTRAPOLATION below 20 GeV (option lowmass=1), outside the range KKMR consider under theoretical control.
  // Nodes 10, 12.5, 15, 17.5 GeV prepended to Table 1:
  //   sigma_hat (variant A): ln(sigma_hat) continued linearly with the 20-25 GeV slope (0.150 / GeV);
  //   1/rho, <n_g>: continued linearly with the 20-25 GeV slopes; alpha_s continued and frozen at 0.35 (KKMR prescription).
  // Variant B (applied as a weight in the analysis, see validation/sel13/lowmass): KKS 1911.09726 sigma_hat divided by the
  //   KKS/KKMR ratio extrapolated exponentially from 20-30 GeV (101 at 20, 35 at 30 GeV): 3.24e6, 5.47e6, 1.06e7, 2.28e7 pb.
  constexpr int LENX = LEN + 4;
  constexpr double EX[LENX]      = {10, 12.5, 15, 17.5, 20, 25, 30, 35, 40, 50, 60, 70, 80, 90, 100, 110, 120, 130, 140, 150};
  constexpr double XSX[LENX]     = {9.02e6, 6.20e6, 4.26e6, 2.93e6, 2.01e6, 9.49e5, 4.64e5, 2.32e5, 1.25e5, 3.89e4, 1.38e4, 5.45e3,
                                    2.36e3, 1.08e3, 5.44e2, 2.79e2, 1.53e2, 8.56e1, 4.99e1, 3.01e1};
  constexpr double INVRHOX[LENX] = {1.11, 1.255, 1.40, 1.545, 1.69, 1.98, 2.27, 2.52, 2.84, 3.38, 3.87, 4.33,
                                    4.85, 5.24, 5.82, 6.21, 6.71, 7.13, 7.57, 8.00};
  constexpr double ALPHASX[LENX] = {0.350, 0.350, 0.348, 0.3375, 0.327, 0.306, 0.290, 0.279, 0.267, 0.251, 0.241, 0.232,
                                    0.224, 0.219, 0.213, 0.209, 0.205, 0.201, 0.198, 0.195};
  constexpr double NGX[LENX]     = {6.27, 6.655, 7.04, 7.425, 7.81, 8.58, 9.07, 9.61, 9.67, 10.56, 10.89, 11.38,
                                    11.67, 12.31, 12.10, 12.62, 12.77, 13.04, 13.25, 13.45};
}

// sigma_hat is interpolated linearly in ln(sigma_hat) (it falls like M^-4 ... M^-6),
// the other columns linearly in M. M is sampled exactly from the piecewise-exponential sigma_hat(M).
class InstantonTable {
public:
  // throws std::invalid_argument outside [20,150] GeV, or [10,150] GeV with extended = true (extrapolated below 20 GeV)
  InstantonTable(double Mmin, double Mmax, bool extended = false);
  double sigmaHat(double M) const;            // pb
  double sigmaHatLin(double M) const;         // pb, linear in sigma_hat between nodes (variation)
  double invRho(double M) const;              // GeV
  double alphaS(double M) const;
  double meanNg(double M) const;
  double integral() const { return total; }   // Sigma_hat = Int sigma_hat dM over [Mmin,Mmax]  [pb GeV]
  double sampleM(double u) const;             // M with density sigma_hat(M)/Sigma_hat, u uniform in [0,1)
  double mMin() const { return Mlo; }
  double mMax() const { return Mhi; }

private:
  struct Seg { double a, b, s0, k, I; };      // sigma_hat = s0 exp(-k (M-a)) on [a,b]; I = integral
  double lin(const double* y, double M) const;
  int interval(double M) const;
  const double *e_, *xs_, *ir_, *as_, *ng_;
  int len_;
  std::vector<Seg> segs;
  std::vector<double> cum;
  double total, Mlo, Mhi;
};

#endif
