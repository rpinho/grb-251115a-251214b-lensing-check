"""Light-curve machinery for FREEZE T2/T5 (GBM CTIME, NaI ch1-4)."""
import numpy as np
from astropy.io import fits
from scipy import stats, optimize

FINE = 0.064
CH = slice(1, 5)          # CTIME channels 1-4 ~ 12-300 keV

def read_ctime(path):
    with fits.open(path) as h:
        tt = h[0].header["TRIGTIME"]
        d = h["SPECTRUM"].data
        t0 = d["TIME"] - tt; t1 = d["ENDTIME"] - tt
        c = d["COUNTS"][:, CH].sum(1).astype(float)
        ex = d["EXPOSURE"].astype(float)
    return t0, t1, c, ex

def to_grid(t0, t1, c, ex, lo=-120.0, hi=250.0):
    """Proportional redistribution onto a fixed 64 ms grid anchored at trigger.
    Returns grid start times, counts, exposure, and flag (native width <= 0.065)."""
    edges = np.arange(lo, hi + FINE / 2, FINE)
    n = len(edges) - 1
    C = np.zeros(n); E = np.zeros(n); fine = np.zeros(n, bool); cover = np.zeros(n)
    m = (t1 > lo) & (t0 < hi)
    for a, b, cc, ee in zip(t0[m], t1[m], c[m], ex[m]):
        w = b - a
        if w <= 0: continue
        i0 = max(int(np.floor((a - lo) / FINE)), 0); i1 = min(int(np.ceil((b - lo) / FINE)), n)
        for i in range(i0, i1):
            ov = min(b, edges[i + 1]) - max(a, edges[i])
            if ov <= 0: continue
            f = ov / w
            C[i] += cc * f; E[i] += ee * f; cover[i] += ov
            if w <= 0.065: fine[i] = True
    good = cover > 0.5 * FINE
    return edges[:-1], C, E, fine & good, good

def load(paths):
    """Sum detectors on the grid. paths: list of CTIME files."""
    out = None
    for p in paths:
        g, C, E, fine, good = to_grid(*read_ctime(p))
        if out is None:
            out = dict(t=g, C=C, E=E / 1.0, fine=fine, good=good, n=1)
        else:
            out["C"] += C; out["E"] += E; out["fine"] &= fine; out["good"] &= good; out["n"] += 1
    out["E"] /= out["n"]                # mean live time per bin (dets share deadtime closely)
    return out

def background(lc, t90s, t90):
    """Order-2 polynomial on [-60,-5] and [t90_end+10, t90_end+80]; returns model rate."""
    t, C, E, good = lc["t"] + FINE / 2, lc["C"], lc["E"], lc["good"]
    te = t90s + t90
    m = good & (E > 0) & (((t > -60) & (t < -5)) | ((t > te + 10) & (t < te + 80)))
    r = C[m] / E[m]; w = E[m] ** 2 / np.maximum(C[m], 1)
    p = np.polyfit(t[m], r, 2, w=np.sqrt(w))
    return np.polyval(p, t)

def net_series(lc, bkg):
    E = np.where(lc["E"] > 0, lc["E"], np.nan)
    rate = lc["C"] / E - bkg
    var = np.maximum(lc["C"], 1.0) / E ** 2
    return rate, var

def rebin(x, f):
    n = len(x) // f
    return x[: n * f].reshape(n, f).sum(1) / f

def compare(A, B, winA, maxlag, return_best=False):
    """A, B: dicts with t, rate, var, fine (64 ms grid, same anchor).
    B(t) = k * A(t + tau). Window = winA in A's time; tau on 64 ms grid in [-maxlag, maxlag].
    Returns dict p256, chi256, dof256, r256, k, tau, p64, chi64, dof64."""
    t = A["t"]; i0 = int(round((winA[0] - t[0]) / FINE)); i1 = int(round((winA[1] - t[0]) / FINE))
    i0 = i0 - (i0 % 1)
    nb = (i1 - i0) // 4 * 4; i1 = i0 + nb
    L = int(maxlag / FINE)
    best = None
    a_r, a_v = A["rate"], A["var"]; b_r, b_v = B["rate"], B["var"]
    for s in range(-L, L + 1):
        j0, j1 = i0 - s, i1 - s          # B index: tB = tA - tau  (tau = s*FINE)
        if j0 < 0 or j1 > len(b_r): continue
        ar, av = a_r[i0:i1], a_v[i0:i1]; br, bv = b_r[j0:j1], b_v[j0:j1]
        if not (np.all(np.isfinite(ar)) and np.all(np.isfinite(br))): continue
        # 256 ms
        A4, B4 = rebin(ar, 4), rebin(br, 4); vA4, vB4 = rebin(av, 4) / 4, rebin(bv, 4) / 4
        def chi(k): return np.sum((B4 - k * A4) ** 2 / (vB4 + k * k * vA4))
        k0 = max(np.sum(B4 * A4) / max(np.sum(A4 * A4), 1e-30), 1e-4)
        res = optimize.minimize_scalar(chi, bounds=(1e-4, 10 * k0 + 1), method="bounded")
        c = res.fun
        if best is None or c < best[0]:
            best = (c, s, res.x)
    c, s, k = best
    j0, j1 = i0 - s, i1 - s
    ar, av = a_r[i0:i1], a_v[i0:i1]; br, bv = b_r[j0:j1], b_v[j0:j1]
    A4, B4 = rebin(ar, 4), rebin(br, 4)
    dof = len(A4) - 2
    out = dict(chi256=c, dof256=dof, p256=stats.chi2.sf(c, dof), r256=np.corrcoef(A4, B4)[0, 1], k=k, tau=s * FINE)
    fm = A["fine"][i0:i1] & B["fine"][j0:j1]
    # 64 ms: refit k at fixed tau on fine bins only
    def chi64(kk): return np.sum(((br - kk * ar) ** 2 / (bv + kk * kk * av))[fm])
    r64 = optimize.minimize_scalar(chi64, bounds=(1e-4, 10 * k + 1), method="bounded")
    d64 = int(fm.sum()) - 2
    out.update(chi64=r64.fun, dof64=d64, p64=stats.chi2.sf(r64.fun, d64) if d64 > 0 else np.nan,
               k64=r64.x, r64=np.corrcoef(ar[fm], br[fm])[0, 1] if fm.sum() > 3 else np.nan, nfine=int(fm.sum()))
    if return_best:
        out["series"] = (t[i0:i1], ar, av, br, bv)
    return out

def compare_fast(A, B, winA, maxlag, iters=6):
    """Vectorised version of compare(): all shifts at once; k by iterated weighted LS
    (fixed point of d chi/dk = 0 with variance vB + k^2 vA). Same outputs."""
    t = A["t"]; i0 = int(round((winA[0] - t[0]) / FINE)); i1 = int(round((winA[1] - t[0]) / FINE))
    nb = (i1 - i0) // 4 * 4; i1 = i0 + nb
    L = int(maxlag / FINE)
    S = np.arange(-L, L + 1)
    S = S[(i0 - S >= 0) & (i1 - S <= len(B["rate"]))]
    ar, av = A["rate"][i0:i1], A["var"][i0:i1]
    idx = (np.arange(i0, i1)[None, :] - S[:, None])
    br, bv = B["rate"][idx], B["var"][idx]
    ok = np.all(np.isfinite(br), 1) & np.all(np.isfinite(bv), 1)
    if not np.all(np.isfinite(ar)) or not ok.any():
        return None
    S, br, bv = S[ok], br[ok], bv[ok]
    A4 = rebin(ar, 4); vA4 = rebin(av, 4) / 4
    n4 = nb // 4
    B4 = br.reshape(len(S), n4, 4).mean(2); vB4 = bv.reshape(len(S), n4, 4).mean(2) / 4
    k = np.maximum((B4 * A4).sum(1) / max((A4 * A4).sum(), 1e-30), 1e-4)
    for _ in range(iters):
        w = 1 / (vB4 + (k ** 2)[:, None] * vA4)
        k = np.maximum((B4 * A4 * w).sum(1) / (A4 * A4 * w).sum(1), 1e-4)
    chi = ((B4 - k[:, None] * A4) ** 2 / (vB4 + (k ** 2)[:, None] * vA4)).sum(1)
    j = int(np.argmin(chi)); s = S[j]
    out = dict(chi256=chi[j], dof256=n4 - 2, p256=stats.chi2.sf(chi[j], n4 - 2),
               r256=np.corrcoef(A4, B4[j])[0, 1], k=k[j], tau=s * FINE)
    fm = A["fine"][i0:i1] & B["fine"][i0 - s:i1 - s]
    b1, v1 = br[j], bv[j]; kk = k[j]
    for _ in range(iters):
        w = 1 / (v1 + kk * kk * av)
        kk = max(np.sum((b1 * ar * w)[fm]) / max(np.sum((ar * ar * w)[fm]), 1e-30), 1e-4)
    c64 = np.sum(((b1 - kk * ar) ** 2 / (v1 + kk * kk * av))[fm]); d64 = int(fm.sum()) - 2
    out.update(chi64=c64, dof64=d64, p64=stats.chi2.sf(c64, d64) if d64 > 0 else np.nan, k64=kk, nfine=int(fm.sum()))
    return out
