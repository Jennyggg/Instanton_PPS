// InstantonGenSD: QCD instantons in single-diffractive pp collisions, p p -> p + [gap] + X,
// with the instanton produced in g(Pomeron) + g(proton) fusion.
//
// One run = one x_P slice [xPlo, xPhi]. Kinematics use the representative x_P = sqrt(xPlo*xPhi), so the
// LHE Pomeron beam energy x_P * E_p is exact for every event; the flux is integrated exactly over the slice:
//
//   sigma_slice = S2 * Phi * Int dbeta dx g_P(beta,mu^2) g_p(x,mu^2) sigma_hat(M^2 = beta x x_P s)
//   Phi         = Int_{xPlo}^{xPhi} dx_P Int dt f_{P/p}(x_P,t)
//
// Sampling: M ~ sigma_hat(M) on [Mmin,Mmax], ln(beta) uniform on [ln tau, 0], x = tau/beta,
// tau = M^2/(x_P s). Event weight (pb; its mean over all trials is sigma_slice):
//
//   w = S2 * Phi * Sigma_hat * (2/M) * ln(1/tau) * [beta g_P(beta)] * [x g_p(x)],  Sigma_hat = Int sigma_hat dM.
//
// Orientation "minus" (SD-): intact proton and rapidity gap at -eta. LHE beam 1 = proton (+z, E_p),
// beam 2 = Pomeron 990 (-z, x_P E_p). "plus" (SD+) is the mirror image (beams swapped).
// "both" (default): the pp single-diffractive cross section, gap on either side = 2 x one side. The LHE
// beams are fixed per file, so events alternate between <out>_minus.lhe and <out>_plus.lhe; each file's
// XSECUP is its own side's cross section, so normalising each file to its XSECUP and adding them gives
// the two-sided total. sigma printed and stored in the run tree is the total over the generated sides.

#include "../include/Diffraction.h"
#include "../include/FinalState.h"
#include "../include/KKMRTable.h"
#include "../include/LHEWriterSD.h"
#include "../include/particles.h"
#include "../include/rambo.h"

#include "LHAPDF/LHAPDF.h"
#include "TFile.h"
#include "TLorentzVector.h"
#include "TRandom3.h"
#include "TTree.h"

#include <cmath>
#include <cstdio>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

// ------------------------------------------------------------------ options

struct Options {
  double sqrts = 13000., xPlo = -1, xPhi = -1, xP = -1, dlnxP = 1.0;
  double Mmin = 20., Mmax = 60., S2 = 1.0, mcw = -1;  // mcw < 0: automatic
  long nev = 1000, nscan = 50000;
  int nf = 4, seed = 1, weighted = 0, pomset = -1, validate = 0;
  char fit = 'B';
  std::string scale = "rho", shower = "rho", orient = "both", out = "instantonSD", pdf = "NNPDF31_nnlo_as_0118";
  std::string colour = "random", interp = "log";
  int lowmass = 0;
  int pdfid = 303600;
};

static void usage()
{
  std::cout <<
  "Usage: InstantonGenSD key=value ...\n"
  "  x_P slice   : xPlo=.. xPhi=..   or   xP=.. [dlnxP=1]  (slice = xP*exp(+-dlnxP/2))\n"
  "  sqrts=13000 Mmin=20 Mmax=60      instanton mass window [GeV] (KKMR table: 20-150)\n"
  "  nev=1000 out=instantonSD seed=1  events, output basename (.lhe/.root), random seed\n"
  "  weighted=0|1                     1: weighted events (IDWTUP=4), 0: unweighted (IDWTUP=3)\n"
  "  mcw=<max weight>                 unweighted only; default: 1.5 x max of an nscan=50000 pre-scan\n"
  "  fit=B|A  pomset=<n>              H1 2006 fit (flux + DPDF); pomset overrides Pythia PDF:PomSet\n"
  "  scale=rho|virt|mass              PDF scales: 1/rho for both | 2 GeV (Pomeron), 1 GeV (proton) | M\n"
  "  shower=rho|mass                  SCALUP = 1/rho or M\n"
  "  orient=both|minus|plus           both: gap on either side (x2, files <out>_minus/_plus.lhe) | SD- | SD+\n"
  "  S2=1.0                           constant gap survival factor applied to all weights\n"
  "  colour=random|singlet            colour flow: random lines incl. incoming gluons | colour-singlet instanton\n"
  "  interp=log|lin                   sigma_hat between table nodes: linear in ln(sigma_hat) | linear\n"
  "  nf=4 pdf=NNPDF31_nnlo_as_0118 pdfid=303600   flavours in final state, proton PDF\n"
  "  validate=1                       only compare MC cross section with an independent quadrature\n"
  "  lowmass=1                        allow 10 <= M < 20 GeV: KKMR table EXTRAPOLATED below 20 GeV (not theory-controlled)\n";
}

static Options parse(int argc, char** argv)
{
  Options o;
  for (int i = 1; i < argc; i++) {
    std::string a = argv[i];
    size_t eq = a.find('=');
    if (eq == std::string::npos) throw std::invalid_argument("argument not key=value: " + a);
    std::string k = a.substr(0, eq), v = a.substr(eq + 1);
    if      (k == "sqrts") o.sqrts = std::stod(v);
    else if (k == "xPlo") o.xPlo = std::stod(v);
    else if (k == "xPhi") o.xPhi = std::stod(v);
    else if (k == "xP") o.xP = std::stod(v);
    else if (k == "dlnxP") o.dlnxP = std::stod(v);
    else if (k == "Mmin") o.Mmin = std::stod(v);
    else if (k == "Mmax") o.Mmax = std::stod(v);
    else if (k == "S2") o.S2 = std::stod(v);
    else if (k == "mcw") o.mcw = std::stod(v);
    else if (k == "nev") o.nev = std::stol(v);
    else if (k == "nscan") o.nscan = std::stol(v);
    else if (k == "nf") o.nf = std::stoi(v);
    else if (k == "seed") o.seed = std::stoi(v);
    else if (k == "weighted") o.weighted = std::stoi(v);
    else if (k == "pomset") o.pomset = std::stoi(v);
    else if (k == "validate") o.validate = std::stoi(v);
    else if (k == "fit") o.fit = v.at(0);
    else if (k == "scale") o.scale = v;
    else if (k == "shower") o.shower = v;
    else if (k == "orient") o.orient = v;
    else if (k == "out") o.out = v;
    else if (k == "pdf") o.pdf = v;
    else if (k == "pdfid") o.pdfid = std::stoi(v);
    else if (k == "colour") o.colour = v;
    else if (k == "interp") o.interp = v;
    else if (k == "lowmass") o.lowmass = std::stoi(v);
    else throw std::invalid_argument("unknown option: " + k);
  }
  if (o.xP > 0) { o.xPlo = o.xP * std::exp(-0.5 * o.dlnxP); o.xPhi = o.xP * std::exp(0.5 * o.dlnxP); }
  if (o.xPlo <= 0 || o.xPhi <= o.xPlo || o.xPhi >= 1) throw std::invalid_argument("need 0 < xPlo < xPhi < 1");
  if (o.fit != 'A' && o.fit != 'B') throw std::invalid_argument("fit must be A or B");
  if (o.scale != "rho" && o.scale != "virt" && o.scale != "mass") throw std::invalid_argument("scale must be rho|virt|mass");
  if (o.shower != "rho" && o.shower != "mass") throw std::invalid_argument("shower must be rho|mass");
  if (o.orient != "both" && o.orient != "minus" && o.orient != "plus") throw std::invalid_argument("orient must be both|minus|plus");
  if (o.colour != "random" && o.colour != "singlet") throw std::invalid_argument("colour must be random|singlet");
  if (o.interp != "log" && o.interp != "lin") throw std::invalid_argument("interp must be log|lin");
  if (o.pomset < 0) o.pomset = pomSetForFit(o.fit);
  return o;
}

// ------------------------------------------------------------------ weights

// Factorisation scales (Pomeron-side, proton-side) squared.
static void scales(const std::string& choice, double M, double invRho, double& mu2Pom, double& mu2P)
{
  if (choice == "rho")       { mu2Pom = mu2P = invRho * invRho; }
  else if (choice == "virt") { mu2Pom = 4.0; mu2P = 1.0; }     // KKMR gluon virtualities Q1 = 2, Q2 = 1 GeV
  else                       { mu2Pom = mu2P = M * M; }
}

struct Model {        // one (flux, DPDF, scale) combination
  std::string name;
  double Phi;         // flux integral over the slice
  const PomeronGluon* pom;
  std::string scale;
};

struct Context {
  const Options* opt;
  const InstantonTable* table;
  LHAPDF::PDF* proton;
  double xP, s;
};

// sigma_hat used for the physics (M is always sampled from the ln-interpolated table).
static double sigmaHatTarget(const Context& c, double M)
{
  return c.opt->interp == "lin" ? c.table->sigmaHatLin(M) : c.table->sigmaHat(M);
}

// Event weight [pb] for model m at (M, beta): mean over all trials = slice cross section.
static double weight(const Context& c, const Model& m, double M, double beta)
{
  double tau = M * M / (c.xP * c.s);
  double x = tau / beta;
  double mu2Pom, mu2P;
  scales(m.scale, M, c.table->invRho(M), mu2Pom, mu2P);
  double lumi = m.pom->betaG(beta, mu2Pom) * c.proton->xfxQ2(21, x, mu2P);
  double interpRatio = sigmaHatTarget(c, M) / c.table->sigmaHat(M);
  return c.opt->S2 * m.Phi * c.table->integral() * (2.0 / M) * std::log(1.0 / tau) * lumi * interpRatio;
}

// Independent check: sigma = S2 Phi Int dln(beta) dln(x) [beta g_P][x g_p] sigma_hat(M), Mmin < M < Mmax,
// on a uniform grid in (ln beta, ln x). Does not use the (M, ln beta) Jacobian of the generator.
static double quadrature(const Context& c, const Model& m, int n)
{
  double lnTauMin = std::log(c.table->mMin() * c.table->mMin() / (c.xP * c.s));
  double h = -lnTauMin / n, sum = 0.0;
  for (int i = 0; i < n; i++) {
    double beta = std::exp(lnTauMin + (i + 0.5) * h);
    for (int j = 0; j < n; j++) {
      double x = std::exp(lnTauMin + (j + 0.5) * h);
      double M = std::sqrt(beta * x * c.xP * c.s);
      if (M < c.table->mMin() || M > c.table->mMax()) continue;
      double mu2Pom, mu2P;
      scales(m.scale, M, c.table->invRho(M), mu2Pom, mu2P);
      sum += m.pom->betaG(beta, mu2Pom) * c.proton->xfxQ2(21, x, mu2P) * sigmaHatTarget(c, M);
    }
  }
  return c.opt->S2 * m.Phi * sum * h * h;
}

// ------------------------------------------------------------------ main

int main(int argc, char** argv)
{
  if (argc < 2) { usage(); return 1; }
  Options opt;
  try { opt = parse(argc, argv); } catch (std::exception& e) { std::cerr << "ERROR: " << e.what() << "\n"; usage(); return 1; }

  const double Ep = 0.5 * opt.sqrts, s = opt.sqrts * opt.sqrts;
  const double xP = std::sqrt(opt.xPlo * opt.xPhi);
  // M <= sqrt(x_P s) so that tau <= 1
  double MmaxKin = std::sqrt(xP * s) * (1.0 - 1e-9);
  double Mmax = std::min(opt.Mmax, MmaxKin);
  if (Mmax <= opt.Mmin) { std::cerr << "ERROR: Mmin above kinematic limit sqrt(xP s) = " << MmaxKin << " GeV\n"; return 1; }
  InstantonTable table(opt.Mmin, Mmax, opt.lowmass != 0);

  // Flux and DPDF: nominal fit and the other H1 fit (always paired flux + DPDF).
  char altFit = (opt.fit == 'A') ? 'B' : 'A';
  PomeronFlux flux(opt.fit), fluxAlt(altFit);
  PomeronGluon pomNom(opt.pomset), pomAlt(pomSetForFit(altFit));
  LHAPDF::PDF* proton = LHAPDF::mkPDF(opt.pdf, 0);
  double Phi = flux.sliceIntegral(opt.xPlo, opt.xPhi), PhiAlt = fluxAlt.sliceIntegral(opt.xPlo, opt.xPhi);

  Model nominal{"nominal", Phi, &pomNom, opt.scale};
  std::vector<Model> alts;
  alts.push_back({std::string("fit=") + altFit + " (flux+DPDF PomSet " + std::to_string(pomSetForFit(altFit)) + ")",
                  PhiAlt, &pomAlt, opt.scale});
  for (std::string sc : {"rho", "virt", "mass"})
    if (sc != opt.scale) alts.push_back({"scale=" + sc, Phi, &pomNom, sc});

  Context ctx{&opt, &table, proton, xP, s};

  std::ostringstream hdr;
  hdr << "  sqrts = " << opt.sqrts << " GeV\n"
      << "  x_P slice = [" << opt.xPlo << ", " << opt.xPhi << "], representative x_P = " << xP
      << " (Pomeron beam energy " << xP * Ep << " GeV)\n"
      << "  flux H1 2006 Fit " << opt.fit << ": alpha0 = " << flux.alpha0 << ", alpha' = " << flux.alphaPrime
      << " GeV^-2, B = " << flux.B << " GeV^-2, |t| < " << flux.tcut << " GeV^2; Phi(slice) = " << Phi << "\n"
      << "  Pomeron gluon: Pythia PDF:PomSet = " << opt.pomset << " (PomRescale = 1)\n"
      << "  proton PDF: " << opt.pdf << " (LHAPDF " << opt.pdfid << ")\n"
      << "  sigma_hat, 1/rho, alpha_s, <n_g>: KKMR arXiv:2104.01861 Table 1"
      << (opt.lowmass ? ", EXTRAPOLATED to 10 GeV (variant A, include/KKMRTable.h)" : "") << "\n"
      << "  instanton mass window [" << opt.Mmin << ", " << Mmax << "] GeV, Sigma_hat = " << table.integral() << " pb GeV\n"
      << "  PDF scale = " << opt.scale << ", SCALUP = " << opt.shower << ", N_f = " << opt.nf
      << ", orientation = " << opt.orient << ", S2 = " << opt.S2 << "\n"
      << "  colour flow = " << opt.colour << ", sigma_hat interpolation = " << opt.interp << "\n"
      << "  events: " << (opt.weighted ? "weighted (IDWTUP=4)" : "unweighted (IDWTUP=3)") << ", seed = " << opt.seed << "\n"
      << "  event comment: # xP |t| beta x M y_inst 1/rho n_g\n";
  std::cout << "InstantonGenSD settings:\n" << hdr.str();

  TRandom3 rng(opt.seed);
  const bool both = (opt.orient == "both");
  const int nSides = both ? 2 : 1;      // the two sides have identical cross sections (mirror symmetry)

  // ---------------- validation mode
  if (opt.validate) {
    long n = opt.nscan;
    double sw = 0, sw2 = 0;
    for (long i = 0; i < n; i++) {
      double M = table.sampleM(rng.Rndm());
      double tau = M * M / (xP * s);
      double beta = std::exp(std::log(tau) * rng.Rndm());
      double w = weight(ctx, nominal, M, beta);
      sw += w; sw2 += w * w;
    }
    double mean = nSides * sw / n, err = nSides * std::sqrt((sw2 / n - sw * sw / (double(n) * n)) / n);
    // Midpoint grid with a sharp M-window boundary converges like 1/n: Richardson-extrapolate.
    double q1 = nSides * quadrature(ctx, nominal, 800), q2 = nSides * quadrature(ctx, nominal, 1600), qx = 2 * q2 - q1;
    printf("validate: cross sections for %s\n", both ? "both sides (2 x one side)" : "one side");
    printf("validate: MC         sigma = %.5e +- %.2e pb (%ld trials)\n", mean, err, n);
    printf("validate: quadrature sigma = %.5e pb (800^2), %.5e pb (1600^2), %.5e pb (extrapolated)\n", q1, q2, qx);
    printf("validate: MC/quad - 1 = %+.4f +- %.4f\n", mean / qx - 1, err / qx);
    return 0;
  }

  // ---------------- maximum weight for unweighting
  double wmax = opt.mcw;
  if (!opt.weighted && wmax <= 0) {
    double mx = 0;
    for (long i = 0; i < opt.nscan; i++) {
      double M = table.sampleM(rng.Rndm());
      double tau = M * M / (xP * s);
      double beta = std::exp(std::log(tau) * rng.Rndm());
      mx = std::max(mx, weight(ctx, nominal, M, beta));
    }
    wmax = 1.5 * mx;
    std::cout << "pre-scan: max weight " << mx << " pb in " << opt.nscan << " trials -> wmax = " << wmax << " pb\n";
  }

  // ---------------- outputs
  std::vector<std::string> altNames;
  for (auto& m : alts) altNames.push_back(m.name);
  // One LHE file per side (the beams are fixed per file). Index 0 = SD- (gap at -eta), 1 = SD+.
  std::unique_ptr<LHEWriterSD> lheSide[2];
  for (int side = 0; side < 2; side++) {
    bool m = (side == 0);
    if (!both && m != (opt.orient == "minus")) continue;
    LHEInit init;
    init.idA = m ? 2212 : 990;        init.idB = m ? 990 : 2212;
    init.eA  = m ? Ep : xP * Ep;      init.eB  = m ? xP * Ep : Ep;
    init.pdfgA = init.pdfgB = 0;
    init.pdfsA = m ? opt.pdfid : 0;   init.pdfsB = m ? 0 : opt.pdfid;
    init.idwtup = opt.weighted ? 4 : 3;
    std::string h = hdr.str() + "  this file: " + (m ? "SD- (gap and intact proton at -eta)" : "SD+ (gap and intact proton at +eta)") +
                    (both ? "; XSECUP = this side only, the other side is in the _" + std::string(m ? "plus" : "minus") +
                            " file (pp total = sum of both)\n" : "; XSECUP = this side only\n");
    std::string name = opt.out + (both ? (m ? "_minus" : "_plus") : "") + ".lhe";
    lheSide[side].reset(new LHEWriterSD(name, init, h, altNames));
  }

  TFile fout((opt.out + ".root").c_str(), "RECREATE");
  TTree tree("events", "InstantonGenSD events");
  double tXP = xP, tAbsT, tBeta, tX, tM, tY, tInvRho, tAlphaS, tWeight;
  int tNg, tNout;
  std::vector<double> tWAlt(alts.size()), dPx, dPy, dPz, dE;
  std::vector<int> dId;
  int tSide;
  tree.Branch("side", &tSide);   // -1: gap at -eta (SD-), +1: gap at +eta (SD+)
  tree.Branch("xP", &tXP);       tree.Branch("absT", &tAbsT);   tree.Branch("beta", &tBeta);
  tree.Branch("x", &tX);         tree.Branch("M", &tM);         tree.Branch("yInst", &tY);
  tree.Branch("invRho", &tInvRho); tree.Branch("alphaS", &tAlphaS); tree.Branch("nG", &tNg);
  tree.Branch("nOut", &tNout);   tree.Branch("weight", &tWeight); tree.Branch("weightAlt", &tWAlt);
  tree.Branch("px", &dPx); tree.Branch("py", &dPy); tree.Branch("pz", &dPz); tree.Branch("E", &dE); tree.Branch("id", &dId);

  // ---------------- generation
  long nTrial = 0, nAcc = 0, nOver = 0;
  double sw = 0, sw2 = 0, wmaxSeen = 0;
  std::vector<double> swAlt(alts.size(), 0.0);
  particleBase base;

  while (nAcc < opt.nev) {
    double M = table.sampleM(rng.Rndm());
    double tau = M * M / (xP * s);
    double beta = std::exp(std::log(tau) * rng.Rndm());
    double x = tau / beta;
    double w = weight(ctx, nominal, M, beta);
    std::vector<double> wAlt(alts.size());
    for (size_t k = 0; k < alts.size(); k++) { wAlt[k] = weight(ctx, alts[k], M, beta); swAlt[k] += wAlt[k]; }
    nTrial++; sw += w; sw2 += w * w;
    wmaxSeen = std::max(wmaxSeen, w);

    double xwgtup;
    if (opt.weighted) {
      xwgtup = w;
    } else {
      if (w > wmax) nOver++;
      if (rng.Rndm() * wmax > w) continue;
      xwgtup = 1.0;
    }
    std::vector<double> rw(alts.size());
    for (size_t k = 0; k < alts.size(); k++) rw[k] = (w > 0) ? xwgtup * wAlt[k] / w : 0.0;

    // Incoming gluons in the SD- frame: proton gluon along +z, Pomeron gluon along -z.
    particle gP = base.getParticle(21), gPom = base.getParticle(21);
    gP.p4v.SetPxPyPzE(0, 0, x * Ep, x * Ep);
    gPom.p4v.SetPxPyPzE(0, 0, -beta * xP * Ep, beta * xP * Ep);
    gP.color[0] = gP.color[1] = gPom.color[0] = gPom.color[1] = 0;

    double invRho = table.invRho(M);
    std::vector<particle> outP = buildFinalState(opt.nf, table.meanNg(M), rng);
    if (opt.colour == "singlet") assignColoursSinglet(gP, gPom, outP, rng);
    else assignColours(gP, gPom, outP, opt.nf, rng);

    TLorentzVector tot = gP.p4v + gPom.p4v;
    std::vector<double> masses;
    for (auto& p : outP) masses.push_back(p.mass);
    Rambo rambo(int(outP.size()), tot, masses, int(rng.Integer(2147483646)) + 1);
    rambo.Generate();
    for (size_t i = 0; i < outP.size(); i++) outP[i].p4v = *rambo.GetDecay(int(i));

    // Side of this event: alternate in "both" mode (events are i.i.d., so this is unbiased).
    bool minus = both ? (nAcc % 2 == 0) : (opt.orient == "minus");
    // SD+: mirror z; keep the +z incoming parton first.
    std::vector<particle> parts;
    if (minus) {
      parts.push_back(gP); parts.push_back(gPom);
    } else {
      gP.p4v.SetPz(-gP.p4v.Pz()); gPom.p4v.SetPz(-gPom.p4v.Pz());
      for (auto& p : outP) p.p4v.SetPz(-p.p4v.Pz());
      parts.push_back(gPom); parts.push_back(gP);
    }
    for (auto& p : outP) parts.push_back(p);

    double absT = flux.sampleAbsT(xP, rng.Rndm());
    double yInst = 0.5 * std::log((parts[0].p4v.E() + parts[0].p4v.Pz() + parts[1].p4v.E() + parts[1].p4v.Pz()) /
                                  (parts[0].p4v.E() - parts[0].p4v.Pz() + parts[1].p4v.E() - parts[1].p4v.Pz()));
    int nG = 0;
    for (auto& p : outP) if (p.pid == 21) nG++;

    char cbuf[256];
    snprintf(cbuf, sizeof cbuf, "%.6e %.6e %.6e %.6e %.6e %+.5f %.5f %d", xP, absT, beta, x, M, yInst, invRho, nG);
    double scalup = (opt.shower == "rho") ? invRho : M;
    lheSide[minus ? 0 : 1]->writeEvent(parts, xwgtup, scalup, table.alphaS(M), rw, cbuf);

    tAbsT = absT; tBeta = beta; tX = x; tM = M; tY = yInst; tInvRho = invRho; tAlphaS = table.alphaS(M);
    tNg = nG; tSide = minus ? -1 : +1; tNout = int(outP.size()); tWeight = xwgtup; tWAlt = rw;
    dPx.clear(); dPy.clear(); dPz.clear(); dE.clear(); dId.clear();
    for (auto& p : outP) { dPx.push_back(p.p4v.Px()); dPy.push_back(p.p4v.Py()); dPz.push_back(p.p4v.Pz()); dE.push_back(p.p4v.E()); dId.push_back(p.pid); }
    tree.Fill();
    nAcc++;
    if (opt.nev >= 10 && nAcc % (opt.nev / 10) == 0) std::cout << "  generated " << nAcc << " events (" << nTrial << " trials)\n";
  }

  // ---------------- cross sections
  double sigmaSide = sw / nTrial;
  double sigmaSideErr = std::sqrt((sw2 / nTrial - sigmaSide * sigmaSide) / nTrial);
  double sigma = nSides * sigmaSide, sigmaErr = nSides * sigmaSideErr;   // total over the generated sides
  std::vector<double> sigmaAlt(alts.size());
  for (size_t k = 0; k < alts.size(); k++) sigmaAlt[k] = nSides * swAlt[k] / nTrial;
  double xmaxup = opt.weighted ? wmaxSeen : 1.0;
  for (auto& l : lheSide) if (l) l->close(sigmaSide, sigmaSideErr, xmaxup);   // XSECUP: per side

  printf("sigma(slice) = %.5e +- %.2e pb  (%ld events, %ld trials, efficiency %.4f)\n", sigma, sigmaErr, nAcc, nTrial,
         double(nAcc) / nTrial);
  if (both)
    printf("  gap on either side: %.5e pb per side; %ld events in %s_minus.lhe, %ld in %s_plus.lhe (XSECUP = per side)\n",
           sigmaSide, (nAcc + 1) / 2, opt.out.c_str(), nAcc / 2, opt.out.c_str());
  for (size_t k = 0; k < alts.size(); k++) printf("  alt %zu [%s]: sigma = %.5e pb (ratio %.4f)\n", k + 1,
                                                  alts[k].name.c_str(), sigmaAlt[k], sigmaAlt[k] / sigma);
  if (!opt.weighted && nOver > 0)
    printf("WARNING: %ld trials with weight > wmax = %.4e pb (max seen %.4e): unweighted sample biased, raise mcw\n",
           nOver, wmax, wmaxSeen);

  TTree run("run", "InstantonGenSD run summary");
  double rS = opt.sqrts, rLo = opt.xPlo, rHi = opt.xPhi, rS2 = opt.S2, rSH = table.integral(), rWmax = opt.weighted ? wmaxSeen : wmax;
  long rTrial = nTrial, rAcc = nAcc, rOver = nOver;
  int rSides = nSides;
  run.Branch("sqrts", &rS); run.Branch("xPlo", &rLo); run.Branch("xPhi", &rHi); run.Branch("xP", &tXP);
  run.Branch("Phi", &Phi); run.Branch("PhiAlt", &PhiAlt); run.Branch("SigmaHat", &rSH); run.Branch("S2", &rS2);
  run.Branch("sigma", &sigma); run.Branch("sigmaErr", &sigmaErr);
  run.Branch("nSides", &rSides); run.Branch("sigmaPerSide", &sigmaSide); run.Branch("sigmaAlt", &sigmaAlt);
  run.Branch("nTrial", &rTrial); run.Branch("nAcc", &rAcc); run.Branch("nOver", &rOver); run.Branch("wmax", &rWmax);
  run.Fill();
  fout.Write();
  fout.Close();
  return 0;
}
