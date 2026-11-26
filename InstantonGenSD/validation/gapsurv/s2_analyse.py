#!/usr/bin/env python3
# Dynamic gap survival S^2 = N_diff(MPI-checked, sampleType 2) / N_diff(MPI-unchecked, sampleType 1) for gg -> H(M) stand-ins,
# vs x_P and vs the rapidity of the hard system (oriented: positive = away from the intact proton). Same number of generated events
# in both samples, so the ratio of counts is the survival probability. Binomial errors.
import numpy as np
XB = [1e-4, 1e-3, 3e-3, 1e-2, 3e-2, 0.06, 0.1, 0.2, 0.5]
YB = [-6, -2, 0, 1, 2, 3, 6]
for M in (20, 50, 100):
    try: a1, a2 = np.load(f"dyn_M{M}_st1.npy"), np.load(f"dyn_M{M}_st2.npy")
    except FileNotFoundError: print(f"M {M}: missing"); continue
    def S(m1, m2):
        n1, n2 = m1.sum(), m2.sum()
        return (n2 / n1, np.sqrt(n2) / n1) if n1 > 0 else (np.nan, np.nan)
    tot = S(np.ones(len(a1), bool), np.ones(len(a2), bool))
    print(f"\nM = {M} GeV: diffractive sides unchecked {len(a1)}, checked {len(a2)}; overall S^2 = {tot[0]:.3f} +- {tot[1]:.3f}")
    print("   vs x_P: " + "  ".join(f"[{XB[i]:.0e},{XB[i+1]:.0e}) {S((a1[:,1]>=XB[i])&(a1[:,1]<XB[i+1]), (a2[:,1]>=XB[i])&(a2[:,1]<XB[i+1]))[0]:.3f}"
                                    f"+-{S((a1[:,1]>=XB[i])&(a1[:,1]<XB[i+1]), (a2[:,1]>=XB[i])&(a2[:,1]<XB[i+1]))[1]:.3f} (n={int(((a1[:,1]>=XB[i])&(a1[:,1]<XB[i+1])).sum())})"
                                    for i in range(len(XB) - 1)))
    y1, y2 = -a1[:, 3] * a1[:, 0], -a2[:, 3] * a2[:, 0]
    for lo, hi, lab in ((1e-4, 0.01, "x_P < 0.01"), (0.03, 0.2, "0.03 <= x_P < 0.2")):
        m1, m2 = (a1[:, 1] >= lo) & (a1[:, 1] < hi), (a2[:, 1] >= lo) & (a2[:, 1] < hi)
        print(f"   {lab:<18} vs y (away from proton): " + "  ".join(
            f"[{YB[i]},{YB[i+1]}) {S(m1&(y1>=YB[i])&(y1<YB[i+1]), m2&(y2>=YB[i])&(y2<YB[i+1]))[0]:.3f}" for i in range(len(YB) - 1)))
