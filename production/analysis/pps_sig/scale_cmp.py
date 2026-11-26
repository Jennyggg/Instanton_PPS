#!/usr/bin/env python3
# Signal sensitivity to the MPI / shower starting scale. InstantonGenSD writes SCALUP = 1/rho (~2 GeV); with Pythia's default
# pTmaxMatch = 0 the MPI and the showers start at SCALUP for a parton-only hard final state. Variations (same LHE events, 150 per side):
#   nom : SCALUP = 1/rho (as generated)          scM : SCALUP = M (MPI and showers start at the instanton mass)
#   mpi : SCALUP = 1/rho, MultipartonInteractions:pTmaxMatch = 2 (MPI up to the kinematic limit; showers unchanged)
# NB the pi stand-in sigma_ND = 25 mb was calibrated with the nominal setting; the variations are not re-tuned (upper envelope).
import glob, numpy as np
VARS = (("nom", "SCALUP = 1/rho (nominal)"), ("scM", "SCALUP = M"), ("mpi", "MPI pTmax = kinematic limit"))


def load(x, v):
    out = []
    for f in sorted(glob.glob(f"s_x{x}_m?_obs_v{v}.npz")):
        z = np.load(f); c = list(z["cols"]); a = z["data"]; d = {k: a[:, i] for i, k in enumerate(c)}
        d["w"] = np.full(len(a), float(z["sigma"]) / len(a)); out.append(d)
    return {k: np.concatenate([o[k] for o in out]) for k in out[0]} if out else None


for x, lab in ((7, "low xi 1.8e-3-3.2e-3 (gap analysis)"), (4, "PPS xi 0.079-0.112")):
    print(f"\n==== {lab}")
    print(f"{'variation':<30}{'<N_ch>':>7}{'>=8':>6}{'>=15':>6}{'>=20':>6}{'<RMS>':>7}{'RMS<.7':>7}{'<S_T>':>7}{'S_T>.7':>7}"
          f"{'tight':>7}{'HFprot<4':>9}{'HFprot med':>11}{'HFoth med':>10}{'xi_vis/xi':>10}")
    base = None
    for v, vl in VARS:
        d = load(x, v)
        if d is None: print(f"{vl:<30} missing"); continue
        w = d["w"]; pside = d["side"] < 0      # side -1: intact proton to -z
        hp = np.where(pside, d["hf_m"], d["hf_p"]); ho = np.where(pside, d["hf_p"], d["hf_m"])
        xr = np.where(pside, d["xvB_52"], d["xvA_52"]) / d["xi"]
        av = lambda m: np.average(m, weights=w)
        tight = (d["nch"] >= 20) & (d["st"] >= 0.7) & (d["rms"] < 0.7)
        row = [av(d["nch"]), av(d["nch"] >= 8), av(d["nch"] >= 15), av(d["nch"] >= 20), av(d["rms"]), av(d["rms"] < 0.7), av(d["st"]),
               av(d["st"] >= 0.7), av(tight), av(hp < 4), np.median(hp), np.median(ho), np.median(xr)]
        if base is None: base = row
        print(f"{vl:<30}" + "".join(f"{r:>{wd}.{p}f}" for r, wd, p in zip(row, (7, 6, 6, 6, 7, 7, 7, 7, 7, 9, 11, 10, 10), (1, 2, 2, 3, 2, 3, 2, 2, 4, 3, 0, 0, 2))))
        if v != "nom":
            print(f"{'   ratio to nominal':<30}" + "".join(f"{(r/b if b else float('nan')):>{wd}.2f}" for r, b, wd in zip(row, base, (7, 6, 6, 6, 7, 7, 7, 7, 7, 9, 11, 10, 10))))
