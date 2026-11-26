#include "../include/KKMRTable.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

using namespace kkmr;

// Index i such that e_[i] <= M <= e_[i+1].
int InstantonTable::interval(double M) const
{
  int i = int(std::upper_bound(e_, e_ + len_, M) - e_) - 1;
  return std::max(0, std::min(i, len_ - 2));
}

InstantonTable::InstantonTable(double Mmin, double Mmax, bool extended) : total(0.0), Mlo(Mmin), Mhi(Mmax)
{
  e_ = extended ? EX : E; xs_ = extended ? XSX : XS; ir_ = extended ? INVRHOX : INVRHO;
  as_ = extended ? ALPHASX : ALPHAS; ng_ = extended ? NGX : NG; len_ = extended ? LENX : LEN;
  if (Mmin < e_[0] || Mmax > e_[len_ - 1] || Mmin >= Mmax)
    throw std::invalid_argument("InstantonTable: mass range [" + std::to_string(Mmin) + ", " + std::to_string(Mmax) +
                                "] GeV not inside the table [" + std::to_string(e_[0]) + ", 150] GeV");
  for (int i = 0; i < len_ - 1; i++) {
    double a = std::max(Mmin, e_[i]), b = std::min(Mmax, e_[i + 1]);
    if (b <= a) continue;
    double k  = std::log(xs_[i] / xs_[i + 1]) / (e_[i + 1] - e_[i]);
    double s0 = sigmaHat(a);
    double I  = (std::fabs(k * (b - a)) > 1e-12) ? s0 * (1.0 - std::exp(-k * (b - a))) / k : s0 * (b - a);
    segs.push_back({a, b, s0, k, I});
    total += I;
    cum.push_back(total);
  }
}

double InstantonTable::sigmaHat(double M) const
{
  int i = interval(M);
  double f = (M - e_[i]) / (e_[i + 1] - e_[i]);
  return std::exp(std::log(xs_[i]) + f * (std::log(xs_[i + 1]) - std::log(xs_[i])));
}

double InstantonTable::sigmaHatLin(double M) const { return lin(xs_, M); }

double InstantonTable::lin(const double* y, double M) const
{
  int i = interval(M);
  double f = (M - e_[i]) / (e_[i + 1] - e_[i]);
  return y[i] + f * (y[i + 1] - y[i]);
}

double InstantonTable::invRho(double M) const { return lin(ir_, M); }
double InstantonTable::alphaS(double M) const { return lin(as_, M); }
double InstantonTable::meanNg(double M) const { return lin(ng_, M); }

double InstantonTable::sampleM(double u) const
{
  double target = u * total;
  size_t j = std::lower_bound(cum.begin(), cum.end(), target) - cum.begin();
  if (j >= segs.size()) j = segs.size() - 1;
  const Seg& s = segs[j];
  double r = target - (j ? cum[j - 1] : 0.0);  // in [0, s.I]
  double M = (std::fabs(s.k * (s.b - s.a)) > 1e-12) ? s.a - std::log(1.0 - r * s.k / s.s0) / s.k
                                                    : s.a + r / s.s0;
  return std::min(std::max(M, s.a), s.b);
}
