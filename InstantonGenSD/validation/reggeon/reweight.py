#!/usr/bin/env python3
# Effect of diffractive-model uncertainties on the instanton signal NORMALISATION and SHAPE (M, instanton rapidity, beta), by exact
# per-event reweighting of InstantonGenSD truth events (unweighted with the nominal model: H1 2006 Fit B flux + Fit B NLO DPDF,
# PDF scale mu = 1/rho on both sides). The proton-side PDF is unchanged and cancels.
#   Fit A        : generator's own alternative weight (flux alpha0 1.118 + Fit A NLO), cross-checked with the tables here
#   Fit B LO     : DPDF Fit B LO (same flux)
#   scale virt / mass : generator's alternative weights (PDF scales 2 GeV / 1 GeV, or M)
#   + Reggeon    : weight 1 + n_IR F_IR(xi) g_pi(beta, mu2) / (F_IP(xi) g_IP(beta, mu2)); H1 2006 Fit B n_IR = 1.4e-3,
#                  alpha_IR(0) = 0.5, alpha' 0.3, B 1.6 (Table 2/3); variations n_IR 1.0/1.8e-3, alpha_IR(0) 0.4/0.6; pion = GRV LO
import glob, re, numpy as np, uproot
MP = 0.938272
T = np.loadtxt("gtab2.txt"); LB = np.unique(T[:, 0]); LM = np.unique(T[:, 1])
G = {k: T[:, i].reshape(len(LM), len(LB)) for k, i in (("A", 2), ("B", 3), ("Blo", 4), ("pi", 5))}


def g(k, beta, mu2):          # bilinear interpolation in (log10 mu2, log10 beta)
    lb, lm = np.log10(beta), np.log10(mu2)
    ib = np.clip(np.searchsorted(LB, lb) - 1, 0, len(LB) - 2); im = np.clip(np.searchsorted(LM, lm) - 1, 0, len(LM) - 2)
    fb = (lb - LB[ib]) / (LB[ib + 1] - LB[ib]); fm = (lm - LM[im]) / (LM[im + 1] - LM[im])
    z = G[k]
    return (1 - fm) * ((1 - fb) * z[im, ib] + fb * z[im, ib + 1]) + fm * ((1 - fb) * z[im + 1, ib] + fb * z[im + 1, ib + 1])


def flux(x, a0, ap, B):
    b = B + 2 * ap * np.log(1 / x); tmin = MP**2 * x**2 / (1 - x)
    f = x ** (1 - 2 * a0) * (np.exp(-b * tmin) - np.exp(-b)) / b
    b3 = B + 2 * ap * np.log(1 / 0.003); f3 = 0.003 ** (1 - 2 * a0) * (np.exp(-b3 * MP**2 * 0.003**2 / 0.997) - np.exp(-b3)) / b3
    return f / (0.003 * f3)


IPB, IPA = (1.111, 0.06, 5.5), (1.118, 0.06, 5.5)


def load(pattern):
    ev, sig = [], []
    for f in sorted(glob.glob(pattern)):
        u = uproot.open(f); t = u["events"].arrays(["xP", "beta", "M", "yInst", "invRho", "side", "weightAlt"], library="np")
        wa = np.array([np.asarray(v) for v in t["weightAlt"]]); n = len(t["M"])
        s = float(u["run"].arrays(["sigma"], library="np")["sigma"][0])
        d = {k: t[k] for k in ("xP", "beta", "M", "yInst", "invRho", "side")}; d.update(wA=wa[:, 0], wV=wa[:, 1], wM=wa[:, 2], w=np.full(n, s / n))
        ev.append(d)
    return {k: np.concatenate([e[k] for e in ev]) for k in ev[0]}


SETS = {"low xi (production)": "/eos/user/j/jinw/instanton_lrg/feasibility/sig/sig_x?_m?_b_truth.root",
        "PPS 0.040-0.079": "/afs/cern.ch/work/j/jinw/public/Instanton_LRG/production/analysis/pps_sig/s_x[23]_m?.root",
        "PPS 0.079-0.159": "/afs/cern.ch/work/j/jinw/public/Instanton_LRG/production/analysis/pps_sig/s_x[45]_m?.root"}
MB = np.array([20, 30, 45, 70, 150])
for name, pat in SETS.items():
    d = load(pat); mu2 = d["invRho"] ** 2; b = d["beta"]; xi = d["xP"]; w = d["w"]
    gB = g("B", b, mu2)
    rA = flux(xi, *IPA) / flux(xi, *IPB) * g("A", b, mu2) / gB
    V = {"Fit A (generator)": d["wA"], "Fit A (tables, check)": rA, "Fit B LO DPDF": g("Blo", b, mu2) / gB,
         "scale virt (2/1 GeV)": d["wV"], "scale mass (M)": d["wM"]}
    for nir, a0 in ((1.4e-3, 0.5), (1.0e-3, 0.5), (1.8e-3, 0.5), (1.4e-3, 0.4), (1.4e-3, 0.6)):
        V[f"+Reggeon n={nir*1e3:.1f}e-3 a0={a0}"] = 1 + nir * flux(xi, a0, 0.3, 1.6) / flux(xi, *IPB) * g("pi", b, mu2) / gB
    print(f"\n==== {name}: {len(w)} events, xi {xi.min():.4f}-{xi.max():.4f}, sigma(M 20-150) = {w.sum()/1e6:.3f} ub; mu = 1/rho median {np.median(d['invRho']):.2f} GeV")
    print(f"   check: Fit A ratio tables/generator median {np.median(rA / d['wA']):.3f} (16-84% {np.percentile(rA/d['wA'],16):.3f}-{np.percentile(rA/d['wA'],84):.3f})")
    print(f"   {'variation':<34}{'norm':>7}  M-shape (ratio/norm) in M bins {list(MB)}      {'d<y>':>6}{'d<lnb>':>8}")
    yo = d["yInst"]                      # lab-frame instanton rapidity (shift only; sign convention irrelevant for a difference)
    for vn, r in V.items():
        nrm = np.sum(w * r) / np.sum(w)
        shape = [np.sum((w * r)[(d["M"] >= MB[i]) & (d["M"] < MB[i + 1])]) / np.sum(w[(d["M"] >= MB[i]) & (d["M"] < MB[i + 1])]) / nrm for i in range(4)]
        dy = np.average(np.abs(yo), weights=w * r) - np.average(np.abs(yo), weights=w)
        dlb = np.average(np.log(b), weights=w * r) - np.average(np.log(b), weights=w)
        print(f"   {vn:<34}{nrm:>7.3f}  " + "  ".join(f"{s:5.3f}" for s in shape) + f"{dy:>12.3f}{dlb:>8.3f}")
