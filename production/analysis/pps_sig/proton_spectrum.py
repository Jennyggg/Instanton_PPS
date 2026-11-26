# Final-state protons from inclusive inelastic pp (Pythia 8.312, CMS CP5 + sigmaRefPomP 7): per-collision spectrum in xi and |t| per
# arm, by process type, to derive the PPS acceptance x efficiency from the data proton spectrum.
import sys, numpy as np, pythia8
N = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
py = pythia8.Pythia("", False)
for s in ["Beams:eCM = 13000", "SoftQCD:inelastic = on", "Next:numberCount = 0", "Next:numberShowEvent = 0", "Next:numberShowInfo = 0",
          "Next:numberShowProcess = 0", "Random:setSeed = on", "Random:seed = 777", "Tune:preferLHAPDF = 2", "ParticleDecays:limitTau0 = on",
          "ParticleDecays:tau0Max = 10", "Tune:pp 14", "Tune:ee 7", "MultipartonInteractions:ecmPow=0.03344", "MultipartonInteractions:bProfile=2",
          "MultipartonInteractions:pT0Ref=1.41", "MultipartonInteractions:coreRadius=0.7634", "MultipartonInteractions:coreFraction=0.63",
          "ColourReconnection:range=5.176", "SigmaTotal:zeroAXB=off", "SpaceShower:alphaSorder=2", "SpaceShower:alphaSvalue=0.118",
          "SigmaProcess:alphaSvalue=0.118", "SigmaProcess:alphaSorder=2", "MultipartonInteractions:alphaSvalue=0.118",
          "MultipartonInteractions:alphaSorder=2", "TimeShower:alphaSorder=2", "TimeShower:alphaSvalue=0.118", "SigmaTotal:mode = 0",
          "SigmaTotal:sigmaEl = 21.89", "SigmaTotal:sigmaTot = 100.309", "PDF:pSet=LHAPDF6:NNPDF31_nnlo_as_0118", "Diffraction:sigmaRefPomP = 7",
          "PDF:PomSet = 4"]:
    py.readString(s)
py.init()
rows = []
for i in range(N):
    if not py.next(): continue
    code = py.infoPython().code()
    for p in py.event:
        if p.isFinal() and p.id() == 2212 and abs(p.pz()) > 0.5 * 6500:
            xi = 1 - abs(p.pz()) / 6500.0
            rows.append((i, code, 0 if p.pz() > 0 else 1, xi, p.pT() ** 2))
np.save("proton_spectrum.npy", np.array(rows)); print("events", N, "sigma_gen mb", py.infoPython().sigmaGen())
