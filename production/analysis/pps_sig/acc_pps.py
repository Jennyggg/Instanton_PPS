#!/usr/bin/env python3
# Signal acceptance for a PPS-tagged instanton search with 2017H low-PU ZeroBias data.
#  1. PPS acceptance x efficiency per arm vs xi: data protons per colliding crossing (UL ZeroBias, run 307076, data_02 file: ctppsProtons
#     singleRP / multiRP) / (mu x Pythia protons per inelastic collision) [Pythia 8.312 CP5 + sigmaRefPomP 7, proton_spectrum.npy].
#  2. Signal (InstantonGenSD, S2 = 0.1, M 20-150 GeV, both sides) per xi slice: sigma, PPS-tagged yield in the parking, particle-level
#     central observables, HF energy, xi reconstructed from visible particles vs the proton xi.
import glob, re, numpy as np
import os
SCR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")   # pps_{singleRP,multiRP}.npy from run_pps_spectrum.sh
MU, NCROSS, L_PARK = 2.75, 21474, 51.8e-3      # mu (nPV fit); NCROSS = colliding crossings read (printed by run_pps_spectrum.sh); parking lumi [pb^-1]
EDGES = np.array([0.0200, 0.0282, 0.0398, 0.0562, 0.0794, 0.1122, 0.1585, 0.2239])

# ---------------- 1. PPS acceptance x efficiency from data / Pythia
mc = np.load("proton_spectrum.npy")            # (event, code, arm, xi, pT^2)
nmc = int(open("proton_spectrum.log").read().split("events")[1].split()[0]) if "events" in open("proton_spectrum.log").read() else 30000
print(f"Pythia inclusive: {nmc} collisions, {len(mc)} final-state protons with xi < 0.5")
ACC = {}
for kind in ("singleRP", "multiRP"):
    d = np.load(f"{SCR}/pps_{kind}.npy")       # (xi, t, arm)
    print(f"\n{kind}: PPS acceptance x efficiency per arm (data protons per crossing / (mu x Pythia protons per collision)):")
    print(f"   {'xi bin':<15}" + "".join(f"{'arm '+str(a)+' (data/MC)':>22}" for a in (0, 1)) + f"{'MC process mix ND/SD/DD':>28}")
    for a in (0, 1): ACC[(kind, a)] = np.zeros(len(EDGES) - 1)
    for i in range(len(EDGES) - 1):
        lo, hi = EDGES[i], EDGES[i + 1]; line = f"   {lo:.4f}-{hi:.4f}"
        for a in (0, 1):
            nd = np.sum((d[:, 2] == a) & (d[:, 0] >= lo) & (d[:, 0] < hi)) / NCROSS
            m = (mc[:, 2] == a) & (mc[:, 3] >= lo) & (mc[:, 3] < hi); nm = MU * m.sum() / nmc
            ACC[(kind, a)][i] = nd / nm if nm > 0 else np.nan
            line += f"{nd/nm if nm > 0 else float('nan'):>14.2f} ({nd:.4f})"
        m = (mc[:, 3] >= lo) & (mc[:, 3] < hi)
        mix = [np.mean(np.isin(mc[m, 1], c)) for c in ([101], [103, 104], [105])]
        line += f"{'':>6}{mix[0]:.2f}/{mix[1]:.2f}/{mix[2]:.2f}"
        print(line)

# the data/MC ratio exceeds 1 (Pythia under-predicts leading protons; singleRP counts each pot): use only its SHAPE, normalised to
# the plateau (maximum) per kind and arm; yields below are for a plateau acceptance x efficiency of 1 (scale by the true value).
for k in list(ACC):
    ACC[k] = np.clip(ACC[k] / np.nanmax(ACC[k]), 0, 1)
print("\nrelative PPS acceptance (data/MC shape, plateau = 1):")
for k in sorted(ACC): print(f"   {k[0]:<9} arm {k[1]}: " + " ".join(f"{x:.2f}" for x in ACC[k]))

# ---------------- 2. signal per xi slice
def load(tag):
    z = np.load(f"{tag}_obs.npz"); cols = list(z["cols"]); a = z["data"]
    return {c: a[:, i] for i, c in enumerate(cols)}, float(z["sigma"])

tags = sorted(glob.glob("s_x?_m?_obs.npz"))
X = {}
for f in tags:
    t = f[:-8]; ix = int(re.match(r"s_x(\d)", t).group(1)); d, s = load(t)
    d["w"] = np.full(len(d["nch"]), s / len(d["nch"])); d["ix"] = np.full(len(d["nch"]), ix)
    X.setdefault(ix, []).append(d)
X = {k: {c: np.concatenate([d[c] for d in v]) for c in v[0]} for k, v in X.items()}
# side convention: which orientation of xi_vis(all visible) reproduces the true xi?
allv = {c: np.concatenate([X[k][c] for k in X]) for c in X[0]}
for sv in (-1, 1):
    m = allv["side"] == sv
    print(f"\nside {sv:+d}: median xi_vis(all)/xi with orientation A (proton -> +z) {np.median(allv['xvA_all'][m]/allv['xi'][m]):.2f}, B (-z) {np.median(allv['xvB_all'][m]/allv['xi'][m]):.2f}")
# choose per side the orientation closer to 1
orient = {}
for sv in (-1, 1):
    m = allv["side"] == sv
    orient[sv] = "A" if abs(np.median(allv["xvA_all"][m] / allv["xi"][m]) - 1) < abs(np.median(allv["xvB_all"][m] / allv["xi"][m]) - 1) else "B"
# A uses (E + pz): the system X carries plus-momentum sum(E + pz) = xi sqrt(s) when the intact proton travels to +z -> PPS arm 0
# (data arm 0 = pz > 0); B uses (E - pz): proton to -z -> arm 1.
print("orientation per side:", orient, "(A: intact proton travels to +z -> PPS arm 0;  B: -z -> arm 1)")
ARM = {sv: (0 if o == "A" else 1) for sv, o in orient.items()}

print(f"\n{'slice':<18}{'sigma[ub]':>10}{'A_multi':>9}{'A_single':>9}{'s_multi':>9}{'s_single':>9}{'N_ch>=8':>8}{'>=15':>6}{'>=20':>6}"
      f"{'<N_ch>':>7}{'RMS':>6}{'S_T':>6}{'y_inst':>7}{'HF_p sum':>9}{'HF_o sum':>9}{'xi47/xi':>8}{'xi52/xi':>8}{'16-84%':>12}")
for ix in sorted(X):
    d = X[ix]; w = d["w"]; sg = w.sum() / 1e6
    if ix < len(EDGES) - 1: lab = f"{EDGES[ix]:.3f}-{EDGES[ix+1]:.3f}"
    else: lab = "1.8e-3-3.2e-3 (ref)"
    arm = np.array([ARM[int(s)] for s in d["side"]])
    am = np.array([ACC[("multiRP", a)][ix] if ix < len(EDGES) - 1 else 0.0 for a in arm]); as_ = np.array([ACC[("singleRP", a)][ix] if ix < len(EDGES) - 1 else 0.0 for a in arm])
    sm, ss = (w * am).sum() * L_PARK, (w * as_).sum() * L_PARK
    o = np.array([1 if orient[int(s)] == "A" else 0 for s in d["side"]])
    x47 = np.where(o == 1, d["xvA_47"], d["xvB_47"]); x52 = np.where(o == 1, d["xvA_52"], d["xvB_52"])
    hfp = np.where(arm == 1, d["hf_m"], d["hf_p"]); hfo = np.where(arm == 1, d["hf_p"], d["hf_m"])
    yi = d["yInst"] * np.where(arm == 1, 1, -1)   # oriented: positive = away from the intact proton (assumes yInst in lab frame)
    q16, q84 = np.percentile(x52 / d["xi"], [16, 84])
    print(f"{lab:<18}{sg:>10.3f}{np.average(am, weights=w):>9.3f}{np.average(as_, weights=w):>9.3f}{sm:>9.0f}{ss:>9.0f}"
          f"{np.average(d['nch']>=8, weights=w):>8.2f}{np.average(d['nch']>=15, weights=w):>6.2f}{np.average(d['nch']>=20, weights=w):>6.2f}"
          f"{np.average(d['nch'], weights=w):>7.1f}{np.average(d['rms'], weights=w):>6.2f}{np.average(d['st'], weights=w):>6.2f}"
          f"{np.median(yi):>7.2f}{np.median(hfp):>9.0f}{np.median(hfo):>9.0f}{np.median(x47/d['xi']):>8.2f}{np.median(x52/d['xi']):>8.2f}{q16:>6.2f}-{q84:<5.2f}")
tot = {k: sum((X[ix]["w"] * np.array([ACC[(k, ARM[int(s)])][ix] for s in X[ix]["side"]])).sum() for ix in X if ix < len(EDGES) - 1) * L_PARK for k in ("multiRP", "singleRP")}
sig_pps = sum(X[ix]["w"].sum() for ix in X if ix < len(EDGES) - 1) / 1e6
print(f"\nsignal sigma for xi 0.02-0.22: {sig_pps:.2f} ub; PPS-tagged signal in the 2017H ZeroBias parking ({L_PARK*1e3:.1f} nb^-1): "
      f"multiRP {tot['multiRP']:.0f}, singleRP {tot['singleRP']:.0f} events (before central cuts, all crossings, no pileup veto;\n   relative acceptance shape from data, plateau acceptance x efficiency = 1 -> multiply by the true plateau value)")
