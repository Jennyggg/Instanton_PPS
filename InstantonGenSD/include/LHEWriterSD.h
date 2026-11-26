#ifndef LHEWRITERSD_H
#define LHEWRITERSD_H

// Les Houches Event file writer (LHEF 3.0) for the Pomeron-proton instanton sample.
// XSECUP/XERRUP/XMAXUP are only known after generation: a fixed-width placeholder is
// written in the constructor and overwritten in close().

#include <fstream>
#include <string>
#include <vector>
#include "particles.h"

struct LHEInit {
  int idA, idB;            // beam PDG ids (+z, -z)
  double eA, eB;           // beam energies [GeV]
  int pdfgA, pdfgB;        // PDFGUP
  int pdfsA, pdfsB;        // PDFSUP (LHAPDF id, 0 = not an LHAPDF set)
  int idwtup;              // 3 = unweighted, 4 = weighted (XWGTUP in pb, <XWGTUP> = XSECUP)
};

class LHEWriterSD {
public:
  LHEWriterSD(const std::string& fileName, const LHEInit& init, const std::string& headerText,
              const std::vector<std::string>& altWeightNames);
  // parts: 2 incoming (status -1) followed by outgoing (status 1).
  void writeEvent(const std::vector<particle>& parts, double xwgtup, double scalup, double aqcdup,
                  const std::vector<double>& altWeights, const std::string& comment);
  void close(double xsecPb, double xsecErrPb, double xmaxup);

private:
  std::ofstream oF;
  std::streampos xsecPos;
};

#endif
