// Calibrate a pi+ stand-in for the Pomeron: SoftQCD:nonDiffractive pi+ p with proton (+z, 6500 GeV) and pi+ (-z, x_P*6500),
// CP5 tune, own total cross sections (SigmaTotal:mode = 0) so that sigma_ND = sigmaTot - sigmaEl - diffractive = sND.
// Prints <n_int> and N_ch (pT > 0.5, |eta| < 2.4) to compare with Pythia's soft SD at sigmaRefPomP = 7 mb (n_int 2.01, N_ch 5.13).
// Usage: piCal sND [xP=0.003] [nEv=5000] ["Setting = value" ...]
#include "Pythia8/Pythia.h"
using namespace Pythia8;
int main(int argc, char** argv) {
  double sND = atof(argv[1]), xP = argc > 2 ? atof(argv[2]) : 0.003; int nEv = argc > 3 ? atoi(argv[3]) : 5000;
  Pythia py("", false);
  for (auto s : {"Beams:frameType = 2", "Beams:idA = 2212", "Beams:idB = 211", "Beams:eA = 6500", "Next:numberCount = 0",
       "SoftQCD:nonDiffractive = on", "Tune:pp = 14", "Tune:ee = 7", "PDF:pSet = LHAPDF6:NNPDF31_nnlo_as_0118",
       "MultipartonInteractions:ecmPow = 0.03344", "MultipartonInteractions:bProfile = 2", "MultipartonInteractions:pT0Ref = 1.41",
       "MultipartonInteractions:coreRadius = 0.7634", "MultipartonInteractions:coreFraction = 0.63", "ColourReconnection:range = 5.176",
       "SigmaTotal:zeroAXB = off", "SpaceShower:alphaSorder = 2", "SpaceShower:alphaSvalue = 0.118", "TimeShower:alphaSorder = 2",
       "TimeShower:alphaSvalue = 0.118", "MultipartonInteractions:alphaSorder = 2", "MultipartonInteractions:alphaSvalue = 0.118",
       "ParticleDecays:limitTau0 = on", "ParticleDecays:tau0Max = 10", "SigmaTotal:mode = 0", "SigmaDiffractive:mode = 0"}) py.readString(s);
  py.readString("Beams:eB = " + std::to_string(xP * 6500));
  // own cross sections: tot = ND + el, no diffraction (sigma_ND is what normalises MPI)
  py.readString("SigmaTotal:sigmaTot = " + std::to_string(sND + 1.0));
  py.readString("SigmaTotal:sigmaEl = 1.0");
  py.readString("SigmaTotal:sigmaXB = 0"); py.readString("SigmaTotal:sigmaAX = 0");
  py.readString("SigmaTotal:sigmaXX = 0"); py.readString("SigmaTotal:sigmaAXB = 0");
  for (int i = 4; i < argc; i++) if (!py.readString(argv[i])) { printf("bad setting %s\n", argv[i]); return 3; }
  if (!py.init()) { printf("INIT FAILED\n"); return 1; }
  long n = 0; double sM = 0, sN = 0, f20 = 0; std::vector<double> h(10, 0);
  for (int i = 0; i < nEv; i++) { if (!py.next()) continue;
    int nin = 0; for (int j = 0; j < py.event.size(); j++) if (py.event[j].statusAbs() == 31) nin++;
    int nmpi = 1 + nin / 2, nch = 0;
    for (int j = 0; j < py.event.size(); j++) { const Particle& p = py.event[j];
      if (p.isFinal() && p.isCharged() && p.pT() > 0.5 && std::abs(p.eta()) < 2.4) nch++; }
    n++; sM += nmpi; sN += nch; if (nch > 20) f20++; h[std::min(nmpi, 9)]++; }
  printf("RESULT pi-standin %s sigma_ND=%.1f mb xP=%.4f: <n_int> = %.2f, <N_ch> = %.2f, P(N_ch>20) = %.4f, P(n_int):",
         argc > 4 ? argv[4] : "nominal", sND, xP, sM / n, sN / n, f20 / n);
  for (int k = 1; k < 10; k++) printf(" %d:%.3f", k, h[k] / n); printf("\n");
}
