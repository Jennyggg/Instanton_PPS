// 2D tables of beta*g(beta, mu2): H1 2006 Fit A NLO (iFit 1), Fit B NLO (2), Fit B LO (3) [Pythia PomH1FitAB], pion GRV LO.
#include "Pythia8/Pythia.h"
#include <cstdio>
using namespace Pythia8;
int main(int argc, char** argv) {
  std::string pd = argv[1];
  PomH1FitAB fA(990, 1, 1.0, pd), fB(990, 2, 1.0, pd), fBlo(990, 3, 1.0, pd);
  GRVpiL pi(211);
  printf("# log10beta log10mu2 FitA_NLO FitB_NLO FitB_LO pion_GRVLO   (beta*g)\n");
  for (int j = 0; j <= 40; j++) {
    double mu2 = pow(10.0, 3.0 * j / 40.0);                 // 1 .. 1000 GeV^2
    for (int i = 0; i <= 80; i++) {
      double lb = -4.0 + 4.0 * i / 80.0, b = std::min(pow(10.0, lb), 0.999);
      printf("%.5f %.5f %.6e %.6e %.6e %.6e\n", lb, log10(mu2), fA.xf(21, b, mu2), fB.xf(21, b, mu2), fBlo.xf(21, b, mu2), pi.xf(21, b, mu2));
    }
  }
  return 0;
}
