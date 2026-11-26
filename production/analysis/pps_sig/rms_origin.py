#!/usr/bin/env python3
# Where does the signal's eta RMS come from? Hadronise pi-relabelled InstantonGenSD LHE (nominal settings as had_pps.py) and classify
# each charged track (pT > 0.5 GeV, |eta| < 2.4) as "instanton" if it descends (Pythia event history, through the string) from an
# outgoing hard-process parton, else "other" (pi/Pomeron remnant, proton remnant, MPI, ISR not attached to the instanton strings).
# Also with PartonLevel:MPI off, and MPI + ISR off. Usage: rms_origin.py TAGS... (env NEV per side, VAR = nom|nompi|nompiisr)
import os, sys, numpy as np, pythia8
NEV = int(os.environ.get("NEV", "100")); VAR = os.environ.get("VAR", "nom")
BASE = ["Beams:frameType = 4", "Next:numberCount = 0", "Next:numberShowEvent = 0", "Next:numberShowInfo = 0", "Next:numberShowProcess = 0",
        "Next:numberShowLHA = 0", "Random:setSeed = on", "Random:seed = 4321", "Tune:preferLHAPDF = 2", "Check:epTolErr = 0.01",
        "Beams:setProductionScalesFromLHEF = off", "ParticleDecays:limitTau0 = on", "ParticleDecays:tau0Max = 10", "Tune:pp 14", "Tune:ee 7",
        "MultipartonInteractions:ecmPow=0.03344", "MultipartonInteractions:bProfile=2", "MultipartonInteractions:pT0Ref=1.41",
        "MultipartonInteractions:coreRadius=0.7634", "MultipartonInteractions:coreFraction=0.63", "ColourReconnection:range=5.176",
        "SigmaTotal:zeroAXB=off", "SpaceShower:alphaSorder=2", "SpaceShower:alphaSvalue=0.118", "SigmaProcess:alphaSvalue=0.118",
        "SigmaProcess:alphaSorder=2", "MultipartonInteractions:alphaSvalue=0.118", "MultipartonInteractions:alphaSorder=2",
        "TimeShower:alphaSorder=2", "TimeShower:alphaSvalue=0.118", "PDF:pSet=LHAPDF6:NNPDF31_nnlo_as_0118", "PDF:PomSet = 4",
        "SigmaTotal:mode = 0", "SigmaDiffractive:mode = 0", "SigmaTotal:sigmaTot = 26", "SigmaTotal:sigmaEl = 1", "SigmaTotal:sigmaXB = 0",
        "SigmaTotal:sigmaAX = 0", "SigmaTotal:sigmaXX = 0", "SigmaTotal:sigmaAXB = 0"]
EXTRA = {"nom": [], "nompi": ["PartonLevel:MPI = off"], "nompiisr": ["PartonLevel:MPI = off", "PartonLevel:ISR = off"]}[VAR]
P = "/afs/cern.ch/work/j/jinw/public/Instanton_LRG/production/analysis/pps_sig"
for tag in sys.argv[1:]:
    rows = []
    for side in ("minus", "plus"):
        py = pythia8.Pythia("", False)
        for s in BASE + EXTRA + [f"Beams:LHEF = {P}/{tag}_{side}_pi.lhe"]: py.readString(s)
        py.init(); n = 0
        while n < NEV:
            if not py.next():
                if py.infoPython().atEndOfFile(): break
                continue
            n += 1; ev = py.event
            hard = [i for i in range(ev.size()) if abs(ev[i].status()) == 23]
            eta_i, eta_o = [], []
            for i in range(ev.size()):
                p = ev[i]
                if not (p.isFinal() and p.isCharged()) or p.pT() < 0.5 or abs(p.eta()) > 2.4: continue
                (eta_i if any(p.isAncestor(h) for h in hard) else eta_o).append(p.eta())
            a = np.array(eta_i + eta_o)
            rows.append((len(eta_i), len(eta_o), a.std() if len(a) > 1 else 0, np.std(eta_i) if len(eta_i) > 1 else np.nan,
                         np.std(eta_o) if len(eta_o) > 1 else np.nan))
    r = np.array(rows); ok = (r[:, 0] + r[:, 1]) >= 5
    print(f"{tag} {VAR}: events {len(r)} (N_ch>=5: {ok.sum()}); <N_ch> instanton {r[:,0].mean():.1f}, other {r[:,1].mean():.1f}; "
          f"<RMS> all {np.nanmean(r[ok,2]):.2f}, instanton-only {np.nanmean(r[ok & (r[:,0]>=3),3]):.2f}, other-only {np.nanmean(r[ok & (r[:,1]>=3),4]):.2f}; "
          f"frac instanton {np.mean(r[ok,0]/(r[ok,0]+r[ok,1])):.2f}")
