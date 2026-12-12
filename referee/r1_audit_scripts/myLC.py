"""Referee's independent GBM CTIME light-curve comparison (does NOT import src/lc.py).

Approach: read native CTIME bins, keep only bins fully inside a 64 ms grid anchored at trigger
(post-trigger native bins are 64 ms), assign pre-trigger 256 ms native bins evenly to 4 sub-bins.
Background: polynomial (order k) fit to rates in off-pulse windows, weighted by model-free Poisson var.
Statistic: B_net(t) = k * A_net(t + tau); chi2 with var_B + k^2 var_A; k profiled by 1-D minimisation.
"""
import numpy as np
from astropy.io import fits
from scipy import stats, optimize

DT = 0.064


def read(path, chans=(1, 2, 3, 4)):
    with fits.open(path) as h:
        trig = h["PRIMARY"].header["TRIGTIME"]
        sp = h["SPECTRUM"].data
        eb = h["EBOUNDS"].data
        t0 = sp["TIME"] - trig
        t1 = sp["ENDTIME"] - trig
        cnt = sp["COUNTS"][:, list(chans)].sum(1).astype(float)
        exp = sp["EXPOSURE"].astype(float)
        erange = (float(eb["E_MIN"][chans[0]]), float(eb["E_MAX"][chans[-1]]))
    return t0, t1, cnt, exp, erange


def grid(paths, lo=-1562 * 0.064, hi=200.0):
    """Sum detectors onto a 64 ms grid. Returns centres, counts, livetime (mean over dets), finemask."""
    edges = np.arange(lo, hi + 1e-9, DT)
    n = len(edges) - 1
    C = np.zeros(n); E = np.zeros(n); nat = np.full(n, np.inf); hit = np.zeros(n, int)
    for p in paths:
        t0, t1, c, e, _ = read(p)
        Cd = np.zeros(n); Ed = np.zeros(n); hd = np.zeros(n, bool)
        for a, b, cc, ee in zip(t0, t1, c, e):
            if b <= lo or a >= hi:
                continue
            w = b - a
            # split by overlap with grid cells (pre-trigger 256 ms bins -> 4 cells; odd bins proportionally)
            i0 = int(np.floor((a - lo) / DT + 1e-6)); i1 = int(np.ceil((b - lo) / DT - 1e-6))
            for i in range(max(i0, 0), min(i1, n)):
                ov = min(b, edges[i + 1]) - max(a, edges[i])
                if ov <= 1e-4:
                    continue
                Cd[i] += cc * ov / w; Ed[i] += ee * ov / w; hd[i] = True
                nat[i] = min(nat[i], w) if np.isfinite(nat[i]) else w
        C += Cd; E += Ed; hit += hd
    good = hit == len(paths)
    E = E / len(paths)
    return edges[:-1] + DT / 2, C, E, good, nat


def bkg_model(t, C, E, good, wins, order=2):
    m = good & (E > 0) & np.any([(t > a) & (t < b) for a, b in wins], axis=0)
    r = C[m] / E[m]
    sig = np.sqrt(np.maximum(C[m], 1)) / E[m]
    p = np.polyfit(t[m], r, order, w=1 / sig)
    return np.polyval(p, t)


def net(paths, t90s, t90, order=2, wins=None):
    t, C, E, good, nat = grid(paths)
    te = t90s + t90
    if wins is None:
        wins = [(-60, -5), (te + 10, te + 80)]
    b = bkg_model(t, C, E, good, wins, order)
    with np.errstate(invalid="ignore", divide="ignore"):
        rate = C / E - b
        var = np.maximum(C, 1) / E ** 2
    rate[~good] = np.nan
    return dict(t=t, rate=rate, var=var, bkg=b, E=E, C=C, good=good, nat=nat)


def reb(x, f=4):
    n = len(x) // f
    return x[: n * f].reshape(n, f).mean(1)


def compare(A, B, win, maxlag, binf=4):
    """Return best (over 64 ms lags) chi2 at 256 ms, p, Pearson r, k, tau; plus 64 ms chi2 at that tau."""
    t = A["t"]
    i0 = int(np.argmin(abs(t - DT / 2 - win[0])))
    nb = int(round((win[1] - win[0]) / DT)) // binf * binf
    i1 = i0 + nb
    L = int(round(maxlag / DT))
    ar = A["rate"][i0:i1]; av = A["var"][i0:i1]
    A4 = reb(ar, binf); vA4 = reb(av, binf) / binf
    best = None
    for s in range(-L, L + 1):
        j0 = i0 - s; j1 = i1 - s      # B time = A time - tau, tau = s*DT
        br = B["rate"][j0:j1]; bv = B["var"][j0:j1]
        if np.any(~np.isfinite(br)) or np.any(~np.isfinite(ar)):
            continue
        B4 = reb(br, binf); vB4 = reb(bv, binf) / binf
        f = lambda k: np.sum((B4 - k * A4) ** 2 / (vB4 + k * k * vA4))
        k0 = max(np.dot(A4, B4) / np.dot(A4, A4), 1e-3)
        r = optimize.minimize_scalar(f, bounds=(1e-4, 5 * k0 + 1), method="bounded", options=dict(xatol=1e-7))
        if best is None or r.fun < best["chi"]:
            best = dict(chi=r.fun, k=r.x, s=s, B4=B4, vB4=vB4)
    s = best["s"]; dof = len(A4) - 2
    out = dict(chi256=float(best["chi"]), dof256=dof, p256=float(stats.chi2.sf(best["chi"], dof)),
               r256=float(np.corrcoef(A4, best["B4"])[0, 1]), k=float(best["k"]), tau=s * DT)
    # 64 ms at that lag, only cells whose native width <= 65 ms in both
    br = B["rate"][i0 - s:i1 - s]; bv = B["var"][i0 - s:i1 - s]
    fm = (A["nat"][i0:i1] <= 0.0651) & (B["nat"][i0 - s:i1 - s] <= 0.0651)
    f64 = lambda k: np.sum(((br - k * ar) ** 2 / (bv + k * k * av))[fm])
    r = optimize.minimize_scalar(f64, bounds=(1e-4, 5 * best["k"] + 1), method="bounded")
    d64 = int(fm.sum()) - 2
    out.update(chi64=float(r.fun), dof64=d64, p64=float(stats.chi2.sf(r.fun, d64)), n64=int(fm.sum()))
    out["A4"] = A4; out["vA4"] = vA4; out["B4"] = best["B4"]; out["vB4"] = best["vB4"]
    return out
