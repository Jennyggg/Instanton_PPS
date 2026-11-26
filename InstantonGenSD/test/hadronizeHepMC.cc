// Hadronise InstantonGenSD LHE events with Pythia 8.3 and write HepMC2 (IO_GenEvent, GeV / mm) for the CMSSW_10_6 SIM chain.
// Why not hadronise inside CMSSW_10_6: its Pythia 8.240 drops LHE events whose Pomeron-side incoming gluon is very soft
// ("ProcessContainer::constructProcess: setting mass failed"; 3-50% of the signal, kinematics dependent); Pythia 8.312 does not.
// Settings = CMSSW Configuration/Generator Pythia8CommonSettings + MCTunes2017 PythiaCP5Settings (copied verbatim from
// CMSSW_10_6_30_patch1), then the instanton-specific settings, then any extra "Key = value" arguments.
// Default signal MPI: LHE Pomeron beam relabelled to pi+ (211) and own cross sections with sigma_ND = 25 mb
//   (validation/mpi/piCal: reproduces N_ch of Pythia Pomeron-proton systems at sigmaRefPomP = 7 mb).
// Usage: hadronizeHepMC in.lhe out.hepmc [nEvents=-1] [seed=1] ["Setting = value" ...]
//   MPI off variant: keep the 990 beam in the LHE and pass "PartonLevel:MPI = off".

#include "Pythia8/Pythia.h"
#include "Pythia8Plugins/HepMC2.h"
#include <cstdio>
#include <string>

using namespace Pythia8;

int main(int argc, char** argv)
{
  if (argc < 3) { printf("Usage: hadronizeHepMC in.lhe out.hepmc [nEvents=-1] [seed=1] [\"Setting = value\" ...]\n"); return 1; }
  long nEv = argc > 3 ? atol(argv[3]) : -1;
  int seed = argc > 4 ? atoi(argv[4]) : 1;

  Pythia py;
  py.readString("Beams:frameType = 4");
  py.readString(std::string("Beams:LHEF = ") + argv[1]);
  py.readString("Next:numberCount = 1000");
  py.readString("Random:setSeed = on");
  py.readString("Random:seed = " + std::to_string(seed));
  // --- CMSSW Pythia8CommonSettings (CMSSW_10_6_30_patch1); SLHA:keepSM / minMassSM omitted (no SLHA input)
  for (const char* s : {"Tune:preferLHAPDF = 2", "Main:timesAllowErrors = 10000", "Check:epTolErr = 0.01",
                        "Beams:setProductionScalesFromLHEF = off", "ParticleDecays:limitTau0 = on", "ParticleDecays:tau0Max = 10",
                        "ParticleDecays:allowPhotonRadiation = on"}) py.readString(s);
  // --- CMSSW MCTunes2017 PythiaCP5Settings
  for (const char* s : {"Tune:pp 14", "Tune:ee 7", "MultipartonInteractions:ecmPow=0.03344", "MultipartonInteractions:bProfile=2",
                        "MultipartonInteractions:pT0Ref=1.41", "MultipartonInteractions:coreRadius=0.7634",
                        "MultipartonInteractions:coreFraction=0.63", "ColourReconnection:range=5.176", "SigmaTotal:zeroAXB=off",
                        "SpaceShower:alphaSorder=2", "SpaceShower:alphaSvalue=0.118", "SigmaProcess:alphaSvalue=0.118",
                        "SigmaProcess:alphaSorder=2", "MultipartonInteractions:alphaSvalue=0.118",
                        "MultipartonInteractions:alphaSorder=2", "TimeShower:alphaSorder=2", "TimeShower:alphaSvalue=0.118",
                        "SigmaTotal:mode = 0", "SigmaTotal:sigmaEl = 21.89", "SigmaTotal:sigmaTot = 100.309",
                        "PDF:pSet=LHAPDF6:NNPDF31_nnlo_as_0118"}) py.readString(s);
  // --- instanton signal: Pomeron PDF, pi+ stand-in own cross sections (sigma_ND = 25 mb)
  for (const char* s : {"PDF:PomSet = 4", "SigmaDiffractive:mode = 0", "SigmaTotal:sigmaTot = 26", "SigmaTotal:sigmaEl = 1",
                        "SigmaTotal:sigmaXB = 0", "SigmaTotal:sigmaAX = 0", "SigmaTotal:sigmaXX = 0", "SigmaTotal:sigmaAXB = 0"})
    py.readString(s);
  for (int i = 5; i < argc; i++) {
    if (!py.readString(argv[i])) { printf("RESULT: bad setting '%s'\n", argv[i]); return 3; }
    printf("extra setting: %s\n", argv[i]);
  }
  if (!py.init()) { printf("RESULT: init FAILED\n"); return 2; }

  HepMC::IO_GenEvent out(argv[2], std::ios::out);
  HepMC::Pythia8ToHepMC toHepMC;
  long nOK = 0, nFail = 0;
  for (long i = 0; nEv < 0 || i < nEv; i++) {
    if (!py.next()) { if (py.info.atEndOfFile()) break; nFail++; continue; }
    HepMC::GenEvent* ev = new HepMC::GenEvent(HepMC::Units::GEV, HepMC::Units::MM);
    toHepMC.fill_next_event(py, ev);
    ev->set_event_number(int(nOK + 1));
    out << ev;
    delete ev;
    nOK++;
  }
  py.stat();
  printf("RESULT: events written %ld, failed %ld\n", nOK, nFail);
  return 0;
}
