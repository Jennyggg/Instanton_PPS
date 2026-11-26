#include "../include/Diffraction.h"

#include "Pythia8/Pythia.h"

#include <cmath>
#include <cstdlib>
#include <stdexcept>

static const double MPROTON = 0.938272;
static const double XPNORM  = 0.003;

// ---------------------------------------------------------------- PomeronFlux

PomeronFlux::PomeronFlux(char fit) : alphaPrime(0.06), B(5.5), tcut(1.0), norm(1.0), fitName(fit)
{
  if (fit == 'A')      alpha0 = 1.118;
  else if (fit == 'B') alpha0 = 1.111;
  else throw std::invalid_argument("PomeronFlux: fit must be 'A' or 'B'");
  norm = 1.0 / (XPNORM * unnormalised(XPNORM));
}

double PomeronFlux::absTMin(double xP) const { return MPROTON * MPROTON * xP * xP / (1.0 - xP); }

double PomeronFlux::slope(double xP) const { return B + 2.0 * alphaPrime * std::log(1.0 / xP); }

// Int_{-tcut}^{-tmin} exp(B t) xP^(1 - 2 alpha0 - 2 alpha' t) dt = xP^(1-2 alpha0) [e^{-b tmin} - e^{-b tcut}] / b
double PomeronFlux::unnormalised(double xP) const
{
  double b = slope(xP);
  return std::pow(xP, 1.0 - 2.0 * alpha0) * (std::exp(-b * absTMin(xP)) - std::exp(-b * tcut)) / b;
}

double PomeronFlux::tIntegrated(double xP) const { return norm * unnormalised(xP); }

// Phi = Int_xlo^xhi f dxP = Int xP f(xP) d ln xP  (Simpson in ln xP; integrand is smooth)
double PomeronFlux::sliceIntegral(double xlo, double xhi) const
{
  const int n = 400;  // even
  double a = std::log(xlo), h = (std::log(xhi) - a) / n, sum = 0.0;
  for (int i = 0; i <= n; i++) {
    double x = std::exp(a + i * h);
    double w = (i == 0 || i == n) ? 1.0 : (i % 2 ? 4.0 : 2.0);
    sum += w * x * tIntegrated(x);
  }
  return sum * h / 3.0;
}

double PomeronFlux::sampleAbsT(double xP, double u) const
{
  double b = slope(xP), t0 = absTMin(xP);
  return t0 - std::log(1.0 - u * (1.0 - std::exp(-b * (tcut - t0)))) / b;
}

// ---------------------------------------------------------------- PomeronGluon

int pomSetForFit(char fit) { return fit == 'A' ? 3 : 4; }

PomeronGluon::PomeronGluon(int pomSet) : set(pomSet)
{
  const char* xml = std::getenv("PYTHIA8DATA");
  pythia.reset(new Pythia8::Pythia(xml ? xml : "../share/Pythia8/xmldoc", false));
  pythia->readString("Print:quiet = on");
  pythia->readString("PDF:PomSet = " + std::to_string(pomSet));
  pythia->readString("PDF:PomRescale = 1.0");
  pdf = pythia->getPDFPtr(990);
  if (!pdf) throw std::runtime_error("PomeronGluon: Pythia returned no PDF for PomSet " + std::to_string(pomSet));
}

PomeronGluon::~PomeronGluon() {}

double PomeronGluon::betaG(double beta, double Q2) const { return pdf->xf(21, beta, Q2); }
