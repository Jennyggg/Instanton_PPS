# Reggeon / Pomeron ratio for gluon-initiated instanton production at fixed xi and M:
#   R = n_IR F_IR(xi) Int dln(beta) beta g_pi(beta) x2 g_p(x2)  /  F_IP(xi) Int dln(beta) beta g_IP(beta) x2 g_p(x2),  x2 = M^2/(xi s beta)
# Fluxes: H1 2006 Eq. 14, Table 2/3 (Fit B): IP alpha0 1.111, alpha' 0.06, B 5.5; IR alpha0 0.50, alpha' 0.30, B 1.6, n_IR = 1.4e-3;
# both normalised to x * Int f dt = 1 at x = 0.003 (|t| < 1). Reggeon partons: pion (here GRV LO; H1 used a pion fit, ref. [80]).
import sys, numpy as np, lhapdf
S = 13000.0 ** 2; MP = 0.938272
def F(x, a0, ap, B):
    b = B + 2 * ap * np.log(1 / x); tmin = MP**2 * x**2 / (1 - x)
    return x ** (1 - 2 * a0) * (np.exp(-b * tmin) - np.exp(-b * 1.0)) / b
def Fn(x, *p): return F(x, *p) / (0.003 * F(0.003, *p))
IP, IR, NIR = (1.111, 0.06, 5.5), (0.50, 0.30, 1.6), 1.4e-3
pdf = lhapdf.mkPDF("NNPDF31_nnlo_as_0118", 0)
for mu2 in (100, 625):
    tab = np.loadtxt(f"gtab_mu2_{mu2}.txt"); lb = np.log(tab[:, 0])
    gP = lambda b: np.interp(np.log(b), lb, tab[:, 1]); gR = lambda b: np.interp(np.log(b), lb, tab[:, 2])
    M = 2 * np.sqrt(mu2)
    print(f"\nM = {M:.0f} GeV (mu^2 = {mu2} GeV^2). flux ratio n_IR F_IR/F_IP, gluon-weighted ratio R = sigma_IR/sigma_IP, median beta (Pomeron)")
    print(f"{'xi':>7}{'flux ratio':>11}{'R':>8}{'IR/(IP+IR)':>12}{'beta med':>10}")
    for xi in (0.001, 0.003, 0.01, 0.02, 0.03, 0.05, 0.08, 0.12, 0.2):
        tau = M * M / (xi * S)
        if tau >= 1: continue
        b = np.exp(np.linspace(np.log(max(1.001 * tau, 1e-4)), np.log(0.999), 400)); x2 = tau / b
        gp = np.array([pdf.xfxQ2(21, x, mu2) for x in x2])
        iP, iR = gP(b) * gp, gR(b) * gp
        IPi, IRi = np.trapz(iP, np.log(b)), np.trapz(iR, np.log(b))
        fr = NIR * Fn(xi, *IR) / Fn(xi, *IP); R = fr * IRi / IPi
        c = np.cumsum(iP); bmed = b[np.searchsorted(c, c[-1] / 2)]
        print(f"{xi:>7.3f}{fr:>11.4f}{R:>8.3f}{R/(1+R):>12.3f}{bmed:>10.3g}")
