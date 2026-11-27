#!/usr/bin/env python3
"""Figures for README.md (signal model). Run from the repository root after building the gluon tables:
    source /cvmfs/sft.cern.ch/lcg/views/LCG_106/x86_64-el9-gcc13-opt/setup.sh
    (cd InstantonGenSD/validation/reggeon && ./gtab2 $(dirname $(pythia8-config --xmldoc))/pdfdata/ > gtab2.txt)
    python3 docs/make_figures.py
Inputs: InstantonGenSD/include/KKMRTable.h (KKMR table), InstantonGenSD/validation/reggeon/gtab2.txt (beta*g of the H1 2006 Pomeron
fits and of the pion, from Pythia 8.312), docs/data/sigma_slices.csv (generator cross sections), LHAPDF NNPDF31_nnlo_as_0118.
The flux formula is the same as InstantonGenSD/src/Diffraction.cc (H1 2006, hep-ex/0606004, Eq. 14, Tables 2-3)."""
import os, re, numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "docs", "figures"); os.makedirs(OUT, exist_ok=True)
MP, SQS = 0.938272, 13000.0
C = {"A": "#0072B2", "B": "#D55E00", "Blo": "#009E73", "R": "#CC79A7", "pi": "#555555", "g1": "#E69F00", "g2": "#56B4E9"}
plt.rcParams.update({"font.size": 11, "axes.grid": True, "grid.alpha": 0.3, "figure.dpi": 130, "savefig.bbox": "tight"})

# ---------------------------------------------------------------- flux (same as Diffraction.cc)
def flux_t_int(x, a0, ap, B, tcut=1.0):
    """Int_{-tcut}^{-tmin} dt e^{B t} x^{1 - 2 alpha(t)} with alpha(t) = a0 + ap t (unnormalised)"""
    b = B + 2 * ap * np.log(1 / x); tmin = MP**2 * x**2 / (1 - x)
    return x ** (1 - 2 * a0) * (np.exp(-b * tmin) - np.exp(-b * tcut)) / b


def flux(x, a0, ap, B):          # normalised: x * f(x) = 1 at x = 0.003 (H1 convention)
    return flux_t_int(x, a0, ap, B) / (0.003 * flux_t_int(0.003, a0, ap, B))


FIT_A, FIT_B = (1.118, 0.06, 5.5), (1.111, 0.06, 5.5)
REGGE = (0.50, 0.3, 1.6); NIR = 1.4e-3

# ---------------------------------------------------------------- Fig. 1: flux vs xi
x = np.logspace(-4, np.log10(0.3), 300)
fig, ax = plt.subplots(figsize=(6.4, 4.2))
ax.plot(x, x * flux(x, *FIT_B), color=C["B"], lw=2, label=r"Pomeron, H1 2006 Fit B ($\alpha_{I\!P}(0)=1.111$)")
ax.plot(x, x * flux(x, *FIT_A), color=C["A"], lw=1.5, ls="--", label=r"Pomeron, H1 2006 Fit A ($\alpha_{I\!P}(0)=1.118$)")
lo = np.minimum(1.0e-3 * x * flux(x, 0.4, 0.3, 1.6), 1.8e-3 * x * flux(x, 0.6, 0.3, 1.6))
hi = np.maximum(1.0e-3 * x * flux(x, 0.4, 0.3, 1.6), 1.8e-3 * x * flux(x, 0.6, 0.3, 1.6))
ax.fill_between(x, lo, hi, color=C["R"], alpha=0.25, lw=0)
ax.plot(x, NIR * x * flux(x, *REGGE), color=C["R"], lw=2, label=r"Reggeon $\times\, n_{I\!R}$ ($n_{I\!R}=1.4\times10^{-3}$, $\alpha_{I\!R}(0)=0.5\pm0.1$)")
ax.axvspan(3e-4, 0.03, color="0.85", alpha=0.6, zorder=0); ax.text(1.3e-3, 0.012, "H1 measured\n" + r"$3\times10^{-4}<\xi<0.03$", ha="center", fontsize=9)
ax.axvspan(0.03, 0.2, color=C["g2"], alpha=0.15, zorder=0); ax.text(0.075, 0.012, "PPS\n(2017)", ha="center", fontsize=9)
ax.set(xscale="log", yscale="log", xlim=(1e-4, 0.3), ylim=(5e-3, 5), xlabel=r"$\xi = x_{I\!P}$",
       ylabel=r"$\xi\, f(\xi)$   ($|t|$-integrated, $|t|<1\,\mathrm{GeV}^2$)")
ax.set_title("Pomeron and Reggeon flux in the proton", fontsize=11)
ax.legend(fontsize=8, loc="upper right"); fig.savefig(os.path.join(OUT, "flux_xi.png")); plt.close(fig)

# ---------------------------------------------------------------- Fig. 2: t distribution
fig, ax = plt.subplots(figsize=(5.6, 3.9))
t = np.linspace(0, 1, 400)
for xi, col in ((1e-3, C["A"]), (0.03, C["B"]), (0.1, C["Blo"])):
    a0, ap, B = FIT_B; b = B + 2 * ap * np.log(1 / xi); tmin = MP**2 * xi**2 / (1 - xi)
    tt = t[t >= tmin]; d = np.exp(-b * tt); d /= np.trapz(d, tt)
    ax.plot(tt, d, color=col, lw=2, label=fr"$\xi={xi:g}$: $b={b:.2f}$ GeV$^{{-2}}$, $\langle|t|\rangle={np.trapz(tt*d, tt):.2f}$ GeV$^2$, $|t|_{{min}}={tmin:.1e}$")
ax.set(yscale="log", xlim=(0, 1), ylim=(1e-2, 10), xlabel=r"$|t|$  [GeV$^2$]", ylabel=r"$(1/\sigma)\, d\sigma/d|t|$  [GeV$^{-2}$]")
ax.set_title(r"Proton momentum transfer: $e^{-b|t|}$, $b=B_{I\!P}+2\alpha'_{I\!P}\ln(1/\xi)$", fontsize=10)
ax.legend(fontsize=8); fig.savefig(os.path.join(OUT, "t_distribution.png")); plt.close(fig)

# ---------------------------------------------------------------- gluon tables
T = np.loadtxt(os.path.join(ROOT, "InstantonGenSD", "validation", "reggeon", "gtab2.txt"))
LB, LM = np.unique(T[:, 0]), np.unique(T[:, 1])
G = {k: T[:, i].reshape(len(LM), len(LB)) for k, i in (("A", 2), ("B", 3), ("Blo", 4), ("pi", 5))}


def g(k, beta, mu2):
    lb, lm = np.log10(beta), np.log10(mu2)
    ib = np.clip(np.searchsorted(LB, lb) - 1, 0, len(LB) - 2); im = np.clip(np.searchsorted(LM, lm) - 1, 0, len(LM) - 2)
    fb = (lb - LB[ib]) / (LB[ib + 1] - LB[ib]); fm = (lm - LM[im]) / (LM[im + 1] - LM[im]); z = G[k]
    return (1 - fm) * ((1 - fb) * z[im, ib] + fb * z[im, ib + 1]) + fm * ((1 - fb) * z[im + 1, ib] + fb * z[im + 1, ib + 1])


# ---------------------------------------------------------------- Fig. 3: Pomeron gluon density
fig, axs = plt.subplots(1, 2, figsize=(10, 3.9), sharey=True)
beta = np.logspace(-3, np.log10(0.95), 200)
for ax, mu2 in zip(axs, (4.0, 100.0)):
    ax.plot(beta, g("B", beta, mu2), color=C["B"], lw=2, label="H1 2006 Fit B NLO (PomSet 4)")
    ax.plot(beta, g("A", beta, mu2), color=C["A"], lw=1.5, ls="--", label="H1 2006 Fit A NLO (PomSet 3)")
    ax.plot(beta, g("Blo", beta, mu2), color=C["Blo"], lw=1.5, ls=":", label="H1 2006 Fit B LO (PomSet 6)")
    ax.plot(beta, g("pi", beta, mu2), color=C["pi"], lw=1.2, ls="-.", label=r"pion (GRV LO), used for the Reggeon")
    ax.set(xscale="log", xlim=(1e-3, 1), ylim=(0, 4), xlabel=r"$\beta$ (momentum fraction of the gluon in the Pomeron)")
    ax.set_title(fr"$\mu^2 = {mu2:g}$ GeV$^2$", fontsize=11)
axs[0].set_ylabel(r"$\beta\, g(\beta, \mu^2)$"); axs[0].legend(fontsize=8)
fig.suptitle(r"Gluon density of the Pomeron (H1 2006 DPDFs, not normalised to unit momentum sum)", fontsize=11, y=1.02)
fig.savefig(os.path.join(OUT, "pomeron_gluon.png")); plt.close(fig)

# ---------------------------------------------------------------- KKMR table
H = open(os.path.join(ROOT, "InstantonGenSD", "include", "KKMRTable.h")).read()
arr = lambda name: np.array([float(v) for v in re.search(name + r"\[LEN\]\s*=\s*\{([^}]*)\}", H).group(1).replace("\n", " ").split(",")])
E, XS, IR, NG = arr("E"), arr("XS"), arr("INVRHO"), arr("NG")

# ---------------------------------------------------------------- Fig. 4: Reggeon fraction for gg -> instanton
import lhapdf
pdf = lhapdf.mkPDF("NNPDF31_nnlo_as_0118", 0)


def reggeon_fraction(xi, M, mu2, a0R=0.5, nIR=NIR):
    tau = M * M / (xi * SQS**2)
    if tau >= 1: return np.nan
    b = np.exp(np.linspace(np.log(max(1.001 * tau, 1e-4)), np.log(0.999), 300)); x2 = tau / b
    gp = np.array([pdf.xfxQ2(21, xx, mu2) for xx in x2])
    IP = np.trapz(g("B", b, mu2) * gp, np.log(b)) * flux(xi, *FIT_B)
    IR_ = np.trapz(g("pi", b, mu2) * gp, np.log(b)) * nIR * flux(xi, a0R, 0.3, 1.6)
    return IR_ / (IP + IR_)


xs = np.logspace(-3, np.log10(0.25), 40)
fig, ax = plt.subplots(figsize=(6.2, 4.1))
for M, col in ((20.0, C["B"]), (50.0, C["A"])):
    mu2 = np.interp(M, E, IR) ** 2
    f = [reggeon_fraction(v, M, mu2) for v in xs]
    flo = [reggeon_fraction(v, M, mu2, 0.6, 1.0e-3) for v in xs]; fhi = [reggeon_fraction(v, M, mu2, 0.4, 1.8e-3) for v in xs]
    ax.fill_between(xs, flo, fhi, color=col, alpha=0.2, lw=0)
    ax.plot(xs, f, color=col, lw=2, label=fr"$M={M:g}$ GeV, $\mu=1/\rho={np.sqrt(mu2):.1f}$ GeV")
    ax.plot(xs, [reggeon_fraction(v, M, (M / 2) ** 2) for v in xs], color=col, lw=1.2, ls="--", label=fr"$M={M:g}$ GeV, $\mu=M/2$")
ax.axvspan(0.03, 0.2, color=C["g2"], alpha=0.15, zorder=0)
ax.set(xscale="log", xlim=(1e-3, 0.25), ylim=(0, 1), xlabel=r"$\xi$", ylabel=r"$\sigma_{I\!R} / (\sigma_{I\!P} + \sigma_{I\!R})$")
ax.set_title(r"Reggeon share of $gg\to I$ (band: $n_{I\!R}=1.0$-$1.8\times10^{-3}$, $\alpha_{I\!R}(0)=0.6$-$0.4$)", fontsize=10)
ax.legend(fontsize=8, loc="upper left"); fig.savefig(os.path.join(OUT, "reggeon_fraction.png")); plt.close(fig)

# ---------------------------------------------------------------- Fig. 5: KKMR inputs
fig, axs = plt.subplots(1, 3, figsize=(12, 3.5))
axs[0].plot(E, XS, "o-", color=C["B"]); axs[0].set(yscale="log", xlabel=r"$M$ [GeV]", ylabel=r"$\hat\sigma(gg\to I)$ [pb]")
axs[1].plot(E, IR, "o-", color=C["A"]); axs[1].set(xlabel=r"$M$ [GeV]", ylabel=r"$1/\rho$ [GeV]")
axs[2].plot(E, NG, "o-", color=C["Blo"]); axs[2].set(xlabel=r"$M$ [GeV]", ylabel=r"$\langle n_g\rangle$")
fig.suptitle("KKMR instanton inputs (arXiv:2104.01861, Table 1)", fontsize=11, y=1.03)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "kkmr_inputs.png")); plt.close(fig)

# ---------------------------------------------------------------- Fig. 6: signal cross section vs xi
S = np.loadtxt(os.path.join(ROOT, "docs", "data", "sigma_slices.csv"), delimiter=",", comments="#", skiprows=2)
fig, ax = plt.subplots(figsize=(6.4, 4.1))
cols = [C["B"], C["A"], C["Blo"], C["R"]]
for k, (m1, m2) in enumerate(((20, 30), (30, 45), (45, 70), (70, 150))):
    s = S[(S[:, 2] == m1) & (S[:, 3] == m2)]; s = s[np.argsort(s[:, 0])]
    xc = np.sqrt(s[:, 0] * s[:, 1]); dl = np.log(s[:, 1] / s[:, 0])
    for grp in (s[:, 1] <= 0.006, s[:, 0] >= 0.019):
        ax.plot(xc[grp], s[grp, 4][...] / dl[grp] / 1e6, "o-", color=cols[k], label=fr"$M$ = {m1}-{m2} GeV" if grp[0] else None)
ax.axvspan(0.03, 0.2, color=C["g2"], alpha=0.15, zorder=0)
ax.set(xscale="log", yscale="log", xlabel=r"$\xi$", ylabel=r"$d\sigma/d\ln\xi$ [$\mu$b]  (both sides, $S^2=0.1$)")
ax.set_title("Generated signal cross section (Fit B, $\mu=1/\\rho$, Pomeron only)", fontsize=10)
ax.legend(fontsize=8); fig.savefig(os.path.join(OUT, "signal_xsec_xi.png")); plt.close(fig)
print("figures written to", OUT)
