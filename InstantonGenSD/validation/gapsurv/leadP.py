# Pythia 8.312 dynamic gap survival (Rasmussen-Sjostrand) for a gluon-gluon stand-in of the instanton: gg -> H with m_H = M.
# sampleType 1: diffractive + nondiffractive, MPI-UNchecked; 2: MPI-checked (diffractive events with MPI between the protons are
# reclassified nondiffractive). S^2 = N_diff(2) / N_diff(1) in bins of x_P and y. Settings: CMS common + CP5, H1 2006 Fit B
# (PomFlux 7, PomSet 4). Hadronisation off (not needed for the classification).
# leadP.py: same settings WITH hadronisation; records leading protons in non-diffractive / diffractive events.
# Usage: dynS2.py M sampleType nEvents seed -> dyn_M<M>_st<type>.npy (rows: intact-proton direction (+1/-1), xP, |t|, y_H lab)
import sys, numpy as np, pythia8
M, ST, N, SEED = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
py = pythia8.Pythia("", False)
for s in ["Beams:eCM = 13000", "HiggsSM:gg2H = on", f"25:m0 = {M}", "25:mWidth = 0.01", "25:doForceWidth = on", "25:mMin = 1", "25:mMax = 1000",
"Next:numberCount = 0", "Next:numberShowEvent = 0", "Next:numberShowInfo = 0",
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
    diff = inf.isHardDiffractiveA() or inf.isHardDiffractiveB()
    best = [np.nan, np.nan]                      # largest-pz proton per arm (+z, -z): xi
    for p in py.event:
        if p.isFinal() and p.id() == 2212 and abs(p.pz()) > 0.5 * 6500:
            a = 0 if p.pz() > 0 else 1; xi = 1 - abs(p.pz()) / 6500.0
            if np.isnan(best[a]) or xi < best[a]: best[a] = xi
    rows.append((int(diff), best[0], best[1]))
np.save(f"lead_M{int(M)}_st{ST}.npy", np.array(rows))
a = np.array(rows); nd = a[:, 0] == 0
for lo, hi in ((0.02, 0.05), (0.05, 0.15), (0.04, 0.16)):
    hit = ((a[:, 1] >= lo) & (a[:, 1] < hi)) | ((a[:, 2] >= lo) & (a[:, 2] < hi))
    print(f"M {M} xi [{lo},{hi}): P(leading proton on either arm | non-diffractive) = {hit[nd].mean():.4f}  | diffractive (survived) = {hit[~nd].mean() if (~nd).any() else float('nan'):.4f}  (n_ND {nd.sum()}, n_diff {(~nd).sum()})")
