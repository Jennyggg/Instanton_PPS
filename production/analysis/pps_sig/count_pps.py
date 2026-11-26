#!/usr/bin/env python3
# Expected diffractive instanton events (M 20-150 GeV, both proton sides) in the 2017H low-PU ZeroBias parking with
#   (1) one collision in the crossing, (2) a PPS-tagged proton (2017 multiRP or singleRP, relative acceptance measured in data,
#   plateau acceptance x efficiency EPS), (3) tracker activity: >= NMIN charged particles pT > 0.5 GeV, |eta| < 2.4 (particle level).
# Signal: InstantonGenSD (H1 2006 Fit B flux + NLO DPDF, PDF scale 1/rho, S2 = 0.1, Pomeron only) + Pythia 8.312 CP5 / pi stand-in.
# Variations by exact per-event reweighting (truth matched to the hadronised events by (side, M)).
import glob, re, numpy as np, uproot
MP = 0.938272
EDGES = np.array([0.0200, 0.0282, 0.0398, 0.0562, 0.0794, 0.1122, 0.1585, 0.2239])
AREL = {("multiRP", 0): [0.02, 0.23, 0.70, 0.75, 1.00, 0.46, 0.00], ("multiRP", 1): [0.01, 0.03, 0.33, 0.87, 1.00, 1.00, 0.21],
        ("singleRP", 0): [0.21, 0.51, 0.97, 0.97, 1.00, 0.47, 0.04], ("singleRP", 1): [0.00, 0.17, 0.63, 1.00, 0.98, 0.77, 0.17]}  # acc_pps.log
ARM = {-1: 1, 1: 0}            # side -1: intact proton to -z (arm 1); side +1: to +z (arm 0)  (acc_pps.py orientation test)
T = np.loadtxt("/afs/cern.ch/work/j/jinw/public/Instanton_LRG/InstantonGenSD/validation/reggeon/gtab2.txt")
LB, LM = np.unique(T[:, 0]), np.unique(T[:, 1]); G = {k: T[:, i].reshape(len(LM), len(LB)) for k, i in (("B", 3), ("Blo", 4), ("pi", 5))}


def g(k, beta, mu2):
    lb, lm = np.log10(beta), np.log10(mu2)
    ib = np.clip(np.searchsorted(LB, lb) - 1, 0, len(LB) - 2); im = np.clip(np.searchsorted(LM, lm) - 1, 0, len(LM) - 2)
    fb = (lb - LB[ib]) / (LB[ib + 1] - LB[ib]); fm = (lm - LM[im]) / (LM[im + 1] - LM[im]); z = G[k]
    return (1 - fm) * ((1 - fb) * z[im, ib] + fb * z[im, ib + 1]) + fm * ((1 - fb) * z[im + 1, ib] + fb * z[im + 1, ib + 1])


def flux(x, a0, ap, B):
    b = B + 2 * ap * np.log(1 / x); f = x ** (1 - 2 * a0) * (np.exp(-b * MP**2 * x**2 / (1 - x)) - np.exp(-b)) / b
    b3 = B + 2 * ap * np.log(1 / 0.003); f3 = 0.003 ** (1 - 2 * a0) * (np.exp(-b3 * MP**2 * 0.003**2 / 0.997) - np.exp(-b3)) / b3
    return f / (0.003 * f3)


rows = []
for f in sorted(glob.glob("s_x[0-6]_m?_obs.npz")):
    tag = f[:-8]; ix = int(re.match(r"s_x(\d)", tag).group(1))
    z = np.load(f); cols = list(z["cols"]); o = z["data"]; sig = float(z["sigma"])
    u = uproot.open(f"{tag}.root"); t = u["events"].arrays(["side", "M", "xP", "beta", "invRho", "weightAlt"], library="np")
    wa = np.array([np.asarray(v) for v in t["weightAlt"]])
    key = {(int(s), round(float(m), 6)): i for i, (s, m) in enumerate(zip(t["side"], t["M"]))}
    idx = np.array([key.get((int(s), round(float(m), 6)), -1) for s, m in zip(o[:, cols.index("side")], o[:, cols.index("M")])])
    ok = idx >= 0; nt = len(t["M"])
    for j in np.where(ok)[0]:
        i = idx[j]
        rows.append((ix, t["side"][i], t["M"][i], t["xP"][i], t["beta"][i], t["invRho"][i] ** 2, wa[i, 0], wa[i, 1], wa[i, 2],
                     o[j, cols.index("nch")], sig / nt, o[j, cols.index("rms")], o[j, cols.index("st")],
                     (o[j, cols.index("xvB_52")] if t["side"][i] < 0 else o[j, cols.index("xvA_52")]) / t["xP"][i],
                     o[j, cols.index("hf_m")] if t["side"][i] < 0 else o[j, cols.index("hf_p")],
                     o[j, cols.index("hf_p")] if t["side"][i] < 0 else o[j, cols.index("hf_m")]))
R = np.array(rows); ix, side, M, xi, beta, mu2, wA, wV, wM, nch, w0, rms, st, xir, hfprot, hfoth = R.T
ix = ix.astype(int)
# hadronisation can fail for a few events: correct the per-event weight so each slice keeps its full cross section
for k in np.unique(ix):
    for tagw in np.unique(w0[ix == k]):
        m = (ix == k) & (w0 == tagw)
nsl = {k: (ix == k).sum() for k in np.unique(ix)}
print(f"matched events {len(R)}; signal sigma xi 0.02-0.22 (M 20-150, S2 0.1) = {w0.sum()/1e6:.2f} ub (matched-event sum)")

gB = g("B", beta, mu2)
REG = lambda nir, a0: 1 + nir * flux(xi, a0, 0.3, 1.6) / flux(xi, 1.111, 0.06, 5.5) * g("pi", beta, mu2) / gB


def count(kind="multiRP", nmin=1, L=51.8e-3, mu=2.55, eps=0.8, S2=0.1, rw=1.0, pu="strict"):
    acc = np.array([AREL[(kind, ARM[int(s)])][k] for s, k in zip(side, ix)])
    p1 = np.exp(-mu) if pu == "strict" else 0.145      # no other collision / no other good PV (data)
    return np.sum(w0 * rw * acc * (nch >= nmin)) * (S2 / 0.1) * eps * p1 * L


nom = count()
np.savez("signal_pps_events.npz", ix=ix, side=side, M=M, xi=xi, nch=nch, w0=w0, rms=rms, st=st, xir=xir, hfprot=hfprot, hfoth=hfoth,
         wA=wA, wV=wV, wM=wM, reg=REG(1.4e-3, 0.5), acc=np.array([AREL[("multiRP", ARM[int(s_)])][k] for s_, k in zip(side, ix)]),
         accs=np.array([AREL[("singleRP", ARM[int(s_)])][k] for s_, k in zip(side, ix)]))
print("\nNOMINAL: 51.8 nb^-1, mu = 2.55, one collision (P = exp(-mu) = %.3f), multiRP tag with plateau eps = 0.8, N_ch >= 1,"
      " S2 = 0.1, H1 Fit B NLO, mu_F = 1/rho, Pomeron only:  N = %.0f events" % (np.exp(-2.55), nom))
V = [("tracker activity N_ch >= 5", dict(nmin=5)), ("tracker activity N_ch >= 15", dict(nmin=15)),
     ("singleRP tag instead of multiRP", dict(kind="singleRP")),
     ("PPS plateau eps = 0.5 / 1.0", [dict(eps=0.5), dict(eps=1.0)]),
     ("mu = 2.75 (nPV fit)", dict(mu=2.75)), ("one reconstructed PV (P = 0.145, data) instead of one collision", dict(pu="1PV")),
     ("luminosity on disk only (21.6 nb^-1)", dict(L=21.6e-3)),
     ("S2 = 0.03 (Pythia dynamic gap survival)", dict(S2=0.03)),
     ("Fit A (flux + DPDF)", dict(rw=wA)), ("Fit B LO DPDF", dict(rw=g("Blo", beta, mu2) / gB)),
     ("PDF scale 2/1 GeV", dict(rw=wV)), ("PDF scale M", dict(rw=wM)),
     ("+ Reggeon (n_IR 1.4e-3, a0 0.5)", dict(rw=REG(1.4e-3, 0.5))),
     ("+ Reggeon low / high (n 1.0e-3 a0 0.6 / n 1.8e-3 a0 0.4)", [dict(rw=REG(1.0e-3, 0.6)), dict(rw=REG(1.8e-3, 0.4))])]
print(f"\n{'variation':<62}{'N':>10}{'ratio':>8}")
for name, v in V:
    vs = v if isinstance(v, list) else [v]
    ns = [count(**x) for x in vs]
    print(f"{name:<62}" + " / ".join(f"{n:.0f}" for n in ns).rjust(10) + " / ".join(f"{n/nom:.2f}" for n in ns).rjust(8 if len(ns) == 1 else 12))
# per xi slice (nominal)
print("\nnominal per xi slice:", "  ".join(f"[{EDGES[k]:.3f},{EDGES[k+1]:.3f}) {np.sum((w0*(nch>=1)*np.array([AREL[('multiRP',ARM[int(s)])][kk] for s,kk in zip(side,ix)]))[ix==k])*0.8*np.exp(-2.55)*51.8e-3:.0f}" for k in range(7)))
# combined envelopes
lo = count(S2=0.03, rw=wV, eps=0.5, mu=2.75); hi = count(S2=0.1, rw=wM * REG(1.8e-3, 0.4), eps=1.0)
print(f"\nextreme corners (not a confidence interval): lowest (S2 0.03, scale 2/1 GeV, eps 0.5, mu 2.75) {lo:.0f};"
      f"  highest (S2 0.1, scale M, Reggeon high, eps 1) {hi:.0f}")
