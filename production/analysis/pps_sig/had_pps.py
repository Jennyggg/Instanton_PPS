#!/usr/bin/env python3
# Hadronise InstantonGenSD LHE (Pomeron beam relabelled to pi+ for MPI, own sigma_ND = 25 mb; CMS common + CP5 + PomSet 4, exactly as
# InstantonGenSD/test/hadronizeHepMC.cc) and record particle-level observables per event:
#   truth: side, xP (= proton xi), |t|, M, yInst (from <tag>.root, matched by order within side; M cross-checked against the LHE partons)
#   central: N_ch (charged, pT > 0.5, |eta| < 2.4), eta RMS, S_T, <eta> (oriented: intact proton at negative eta)
#   HF: visible energy sum in 3 < |eta| < 5 on the proton side and on the other side
#   xi_vis: sum over visible final particles of (E - d pz)/sqrt(s) for |eta| < 2.4 / 4.7 / 5.2 / all, d = direction of the intact
#           proton (both orientations stored; the one matching the true xi identifies the convention)
# Usage: had_pps.py TAG [nmax]   -> TAG_obs.npz
import sys, os, re, subprocess, numpy as np, uproot, pythia8

tag = sys.argv[1]; NMAX = int(sys.argv[2]) if len(sys.argv) > 2 else -1
SCALUP_MODE = os.environ.get("SCALUP_MODE", "rho"); EXTRA = [x for x in os.environ.get("EXTRA", "").split(";") if x.strip()]
SUFFIX = os.environ.get("SUFFIX", "")


def rescale_scalup(src, dst):
    """rewrite SCALUP (4th field of the event header line) to the invariant mass of the outgoing (status 1) LHE partons"""
    lines = open(src).read().split("\n"); out = []; i = 0
    while i < len(lines):
        out.append(lines[i])
        if lines[i].strip() == "<event>":
            h = lines[i + 1].split(); n = int(h[0]); parts = [lines[i + 2 + k].split() for k in range(n)]
            E = px = py_ = pz = 0.0
            for q in parts:
                if q[1] == "1": px += float(q[6]); py_ += float(q[7]); pz += float(q[8]); E += float(q[9])
            h[3] = "%.6e" % np.sqrt(max(E * E - px * px - py_ * py_ - pz * pz, 0)); out.append(" ".join(h)); i += 2; continue
        i += 1
    open(dst, "w").write("\n".join(out))
SQS = 13000.0
truth = uproot.open(f"{tag}.root")["events"].arrays(["side", "xP", "absT", "M", "yInst"], library="np")
sig = float(re.search(r"sigma\(slice\) = (\S+)", open(f"{tag}.gen.txt").read()).group(1))
rows = []
for sname, sval in (("minus", -1), ("plus", 1)):
    lhe = f"{tag}_{sname}.lhe"; pi = f"{tag}_{sname}_pi{SUFFIX}.lhe"
    pat = "0,/^2212 990 /s//2212 211 /" if sname == "minus" else "0,/^990 2212 /s//211 2212 /"
    subprocess.run(f"sed '{pat}' {lhe} > {pi}", shell=True, check=True)
    if SCALUP_MODE == "M": rescale_scalup(pi, pi)
    idx_t = np.where(truth["side"] == sval)[0]
    py = pythia8.Pythia("", False)
    for s in ["Beams:frameType = 4", f"Beams:LHEF = {pi}", "Next:numberCount = 0", "Next:numberShowEvent = 0", "Next:numberShowInfo = 0",
              "Next:numberShowProcess = 0", "Next:numberShowLHA = 0", "Random:setSeed = on", f"Random:seed = {abs(hash(tag + sname)) % 900000000}",
              "Tune:preferLHAPDF = 2", "Main:timesAllowErrors = 10000", "Check:epTolErr = 0.01", "Beams:setProductionScalesFromLHEF = off",
              "ParticleDecays:limitTau0 = on", "ParticleDecays:tau0Max = 10", "ParticleDecays:allowPhotonRadiation = on",
              "Tune:pp 14", "Tune:ee 7", "MultipartonInteractions:ecmPow=0.03344", "MultipartonInteractions:bProfile=2",
              "MultipartonInteractions:pT0Ref=1.41", "MultipartonInteractions:coreRadius=0.7634", "MultipartonInteractions:coreFraction=0.63",
              "ColourReconnection:range=5.176", "SigmaTotal:zeroAXB=off", "SpaceShower:alphaSorder=2", "SpaceShower:alphaSvalue=0.118",
              "SigmaProcess:alphaSvalue=0.118", "SigmaProcess:alphaSorder=2", "MultipartonInteractions:alphaSvalue=0.118",
              "MultipartonInteractions:alphaSorder=2", "TimeShower:alphaSorder=2", "TimeShower:alphaSvalue=0.118", "SigmaTotal:mode = 0",
              "SigmaTotal:sigmaEl = 21.89", "SigmaTotal:sigmaTot = 100.309", "PDF:pSet=LHAPDF6:NNPDF31_nnlo_as_0118",
              "PDF:PomSet = 4", "SigmaDiffractive:mode = 0", "SigmaTotal:sigmaTot = 26", "SigmaTotal:sigmaEl = 1", "SigmaTotal:sigmaXB = 0",
              "SigmaTotal:sigmaAX = 0", "SigmaTotal:sigmaXX = 0", "SigmaTotal:sigmaAXB = 0"] + EXTRA:
        py.readString(s)
    py.init()
    k = 0
    while True:
        if NMAX > 0 and k >= NMAX: break
        if not py.next():
            if py.infoPython().atEndOfFile(): break
            k += 1; continue
        it = idx_t[k] if k < len(idx_t) else -1; k += 1
        # M from the LHE hard-process final partons
        E = px = py_ = pz = 0.0
        for p in py.process:
            if p.isFinal(): E += p.e(); px += p.px(); py_ += p.py(); pz += p.pz()
        Mlhe = np.sqrt(max(E * E - px * px - py_ * py_ - pz * pz, 0.0))
        ch, hf = [], [0.0, 0.0]; xv = np.zeros((2, 4))
        for p in py.event:
            if not (p.isFinal() and p.isVisible()) or p.pT() < 1e-9: continue
            eta = p.eta(); ae = abs(eta)
            if p.isCharged() and p.pT() > 0.5 and ae < 2.4: ch.append((p.pT(), eta, p.phi()))
            if 3 < ae < 5: hf[0 if eta < 0 else 1] += p.e()
            for o, d in enumerate((-1, 1)):              # (E - d pz): d = +1 for a proton going to +z
                v = (p.e() - d * p.pz()) / SQS
                for j, lim in enumerate((2.4, 4.7, 5.2, 99)):
                    if ae < lim: xv[o, j] += v
        ch = np.array(ch) if ch else np.zeros((0, 3))
        n = len(ch); eta_c = ch[:, 1] * (-sval) if n else ch[:, 1]   # orientation fixed below via the side convention test
        if n:
            pxs, pys = ch[:, 0] * np.cos(ch[:, 2]), ch[:, 0] * np.sin(ch[:, 2])
            sxx, syy, sxy = (pxs * pxs).sum(), (pys * pys).sum(), (pxs * pys).sum(); tr = sxx + syy; det = sxx * syy - sxy * sxy
            st = (tr - np.sqrt(max(tr * tr - 4 * det, 0))) / tr if tr > 0 else 0.0
            rms, meta = ch[:, 1].std(), ch[:, 1].mean()
        else: st = rms = meta = 0.0
        rows.append([sval, truth["xP"][it] if it >= 0 else np.nan, truth["absT"][it] if it >= 0 else np.nan,
                     truth["M"][it] if it >= 0 else np.nan, Mlhe, truth["yInst"][it] if it >= 0 else np.nan,
                     n, rms, st, meta, hf[0], hf[1]] + list(xv[0]) + list(xv[1]))
cols = ["side", "xi", "absT", "M", "Mlhe", "yInst", "nch", "rms", "st", "meta", "hf_m", "hf_p",
        "xvA_24", "xvA_47", "xvA_52", "xvA_all", "xvB_24", "xvB_47", "xvB_52", "xvB_all"]
a = np.array(rows, dtype=float)
np.savez(f"{tag}_obs{SUFFIX}.npz", cols=np.array(cols), data=a, sigma=sig)
print(tag, "events", len(a), "sigma(slice) pb", sig, "| M(LHE)-M(truth) max |diff|", np.nanmax(np.abs(a[:, 4] - a[:, 3])))
