# Pythia 8.312 dynamic gap survival (Rasmussen-Sjostrand) for a gluon-gluon stand-in of the instanton: gg -> H with m_H = M.
# sampleType 1: diffractive + nondiffractive, MPI-UNchecked; 2: MPI-checked (diffractive events with MPI between the protons are
# reclassified nondiffractive). S^2 = N_diff(2) / N_diff(1) in bins of x_P and y. Settings: CMS common + CP5, H1 2006 Fit B
# (PomFlux 7, PomSet 4). Hadronisation off (not needed for the classification).
# Usage: dynS2.py M sampleType nEvents seed -> dyn_M<M>_st<type>.npy (rows: intact-proton direction (+1/-1), xP, |t|, y_H lab)
import sys, numpy as np, pythia8
M, ST, N, SEED = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
py = pythia8.Pythia("", False)
for s in ["Beams:eCM = 13000", "HiggsSM:gg2H = on", f"25:m0 = {M}", "25:mWidth = 0.01", "25:doForceWidth = on", "25:mMin = 1", "25:mMax = 1000",
"HadronLevel:all = off", "Next:numberCount = 0", "Next:numberShowEvent = 0", "Next:numberShowInfo = 0",
          "Next:numberShowProcess = 0", "Random:setSeed = on", f"Random:seed = {SEED}",
          "Diffraction:doHard = on", f"Diffraction:sampleType = {ST}", "SigmaDiffractive:PomFlux = 7", "PDF:PomSet = 4",
          "Tune:preferLHAPDF = 2", "Tune:pp 14", "Tune:ee 7", "MultipartonInteractions:ecmPow=0.03344", "MultipartonInteractions:bProfile=2",
          "MultipartonInteractions:pT0Ref=1.41", "MultipartonInteractions:coreRadius=0.7634", "MultipartonInteractions:coreFraction=0.63",
          "ColourReconnection:range=5.176", "SigmaTotal:zeroAXB=off", "SpaceShower:alphaSorder=2", "SpaceShower:alphaSvalue=0.118",
          "SigmaProcess:alphaSvalue=0.118", "SigmaProcess:alphaSorder=2", "MultipartonInteractions:alphaSvalue=0.118",
          "MultipartonInteractions:alphaSorder=2", "TimeShower:alphaSorder=2", "TimeShower:alphaSvalue=0.118", "SigmaTotal:mode = 0",
          "SigmaTotal:sigmaEl = 21.89", "SigmaTotal:sigmaTot = 100.309", "PDF:pSet=LHAPDF6:NNPDF31_nnlo_as_0118"]:
    if not py.readString(s): print("bad setting", s)
py.init()
rows, nacc = [], 0
for i in range(N):
    if not py.next(): continue
    nacc += 1; inf = py.infoPython()
    # isHardDiffractiveA: beam A is diffractively excited, the Pomeron (and x_P, t) comes from beam B, whose proton stays intact
    # and travels to -z (checked in the event record). side = direction of the intact proton.
    for isd, xp, t, side in ((inf.isHardDiffractiveA(), inf.xPomeronB(), inf.tPomeronB(), -1), (inf.isHardDiffractiveB(), inf.xPomeronA(), inf.tPomeronA(), +1)):
        if isd:
            yh = next((p.y() for p in py.process if p.id() == 25), np.nan)
            rows.append((side, xp, abs(t), yh))
np.save(f"dyn_M{int(M)}_st{ST}.npy", np.array(rows))
print(f"M {M} sampleType {ST}: accepted {nacc}, hard-diffractive sides {len(rows)}, sigmaGen {py.infoPython().sigmaGen():.4g} mb")
