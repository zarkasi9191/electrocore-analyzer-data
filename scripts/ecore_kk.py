"""Independent implementation of the linear Voigt Kramers-Kronig test, with the statistic chi2_KK = mean over points of the squared relative residuals.

weighting="none"   : unweighted bounded linear least squares, R_inf free, R_k >= 0 (the procedure
                     used by the ElectroCore software; reproduces its exported chi2_KK).
weighting="modulus": rows weighted by 1/|Z|, all coefficients >= 0 (the |Z|^-1-weighted check).
L="off" | "free" (sign-unconstrained, as in the software) | "positive" (L >= 0).
"""
import numpy as np
from scipy.optimize import lsq_linear

def kk_test(f, Z, M=20, weighting="none", L="off"):
    f = np.asarray(f, float); Z = np.asarray(Z, complex)
    w = 2 * np.pi * f
    tau = np.logspace(np.log10(1 / (2 * np.pi * f.max())), np.log10(1 / (2 * np.pi * f.min())), M)
    cols, lo, hi = [np.ones_like(w, complex)], [-np.inf], [np.inf]       # R_inf
    if L != "off":
        cols.append(1j * w)
        lo.append(-np.inf if L == "free" else 0.0); hi.append(np.inf)
    cols += [1 / (1 + 1j * w * t) for t in tau]
    lo += [0.0] * M; hi += [np.inf] * M
    A = np.array(cols).T
    if weighting == "modulus":
        lo[0] = 0.0
        s = 1 / np.abs(Z)
    else:
        s = np.ones_like(w)
    AA = np.vstack([(A.real.T * s).T, (A.imag.T * s).T]); bb = np.concatenate([Z.real * s, Z.imag * s])
    sc = np.abs(AA).max(0); sc[sc == 0] = 1
    # columns are scaled for conditioning; the bounds are scaled accordingly
    x = lsq_linear(AA / sc, bb, bounds=(np.array(lo) * sc, np.array(hi) * sc),
                   lsmr_tol='auto', max_iter=10000).x / sc
    Zk = A @ x
    d_re = (Z.real - Zk.real) / np.abs(Z); d_im = (Z.imag - Zk.imag) / np.abs(Z)
    out = dict(chi2_kk=float(np.mean(d_re**2 + d_im**2)), delta_re=d_re, delta_im=d_im, Z_kk=Zk, R_inf=float(x[0]))
    if L != "off":
        out["L"] = float(x[1])
    return out

def window(f, Z, fmin, fmax):
    m = (f >= fmin * 0.999) & (f <= fmax * 1.001)
    return f[m], Z[m], m


def kk_signed(f, Z, M=20, weighting="none", C=False):
    """Linear Voigt KK test with sign-free R_k  and an optional
    series capacitance C; ordinary least squares, no inductance."""
    f = np.asarray(f, float); Z = np.asarray(Z, complex)
    w = 2 * np.pi * f
    tau = np.logspace(np.log10(1 / (2 * np.pi * f.max())), np.log10(1 / (2 * np.pi * f.min())), M)
    cols = [np.ones_like(w, complex)] + [1 / (1 + 1j * w * t) for t in tau]
    if C:
        cols.append(1 / (1j * w))
    A = np.array(cols).T
    s = 1 / np.abs(Z) if weighting == "modulus" else np.ones_like(w)
    AA = np.vstack([(A.real.T * s).T, (A.imag.T * s).T]); bb = np.concatenate([Z.real * s, Z.imag * s])
    sc = np.abs(AA).max(0); sc[sc == 0] = 1
    x = np.linalg.lstsq(AA / sc, bb, rcond=None)[0] / sc
    Zk = A @ x
    d_re = (Z.real - Zk.real) / np.abs(Z); d_im = (Z.imag - Zk.imag) / np.abs(Z)
    return dict(chi2_kk=float(np.mean(d_re**2 + d_im**2)), delta_re=d_re, delta_im=d_im, Z_kk=Zk)


_D4 = np.array([1.0, -4.0, 6.0, -4.0, 1.0]) / np.sqrt(70.0)


def noise_level(Z):
    """Relative noise level sigma/|Z| estimated from the spectrum alone (Eqs. S1-S2 of the
    Supporting Information): fourth-order differences of neighbouring points (Gasser et al. 1986;
    Hall et al. 1990), robust median-based scale (median of chi2_1 = 0.4549).
    For random residuals chi2_KK is approximately 2*sigma**2."""
    Z = np.asarray(Z, complex)
    if len(Z) < 9:
        return np.nan
    d = np.convolve(Z, _D4[::-1], mode="valid") / np.abs(Z[2:-2])
    x = np.r_[d.real, d.imag]
    return float(np.sqrt(np.median(x ** 2) / 0.4549))


def runs_test(x):
    """One-sided Wald-Wolfowitz runs test for too few sign runs (a trend). Returns p."""
    from scipy import stats
    x = np.asarray(x, float)
    s = np.sign(x[x != 0])
    n1, n2 = np.sum(s > 0), np.sum(s < 0)
    if n1 == 0 or n2 == 0:
        return 0.0 if len(s) > 8 else 1.0
    runs = 1 + np.sum(s[1:] != s[:-1])
    n = n1 + n2
    mean = 2.0 * n1 * n2 / n + 1.0
    var = 2.0 * n1 * n2 * (2.0 * n1 * n2 - n) / (n ** 2 * (n - 1))
    if var <= 0:
        return 1.0
    return float(stats.norm.cdf((runs - mean) / np.sqrt(var)))


def objective_window(f, Z, test=None, threshold=1e-4, max_frac=0.4):
    """Fewest edge points removed (from either end) such that chi2_KK < threshold.
    Among equally short removals the one with the lowest chi2_KK is chosen.
    Returns (n_removed, n_low, n_high, f_min, f_max, chi2_kk) or None."""
    test = test or (lambda ff, zz: kk_test(ff, zz)["chi2_kk"])
    N = len(f)
    for t in range(0, int(max_frac * N) + 1):
        cands = []
        for lo in range(t + 1):
            hi = t - lo
            v = test(f[lo:N - hi], Z[lo:N - hi])
            if v < threshold:
                cands.append((v, lo, hi))
        if cands:
            v, lo, hi = min(cands)
            return t, lo, hi, float(f[lo]), float(f[N - hi - 1]), float(v)
    return None
