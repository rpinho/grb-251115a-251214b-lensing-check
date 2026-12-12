"""T2: GBM-vs-GBM light-curve test for the target pair, plus stretch (secondary)."""
import json, sys
import numpy as np
sys.path.insert(0, "src")
import lc
from scipy import stats, optimize, interpolate

def prep(name, dets, t90s, t90):
    L = lc.load([f"raw/fermi/glg_ctime_{d}_{name}_v00.pha" for d in dets])
    b = lc.background(L, t90s, t90)
    r, v = lc.net_series(L, b)
    return dict(t=L["t"], rate=r, var=v, fine=L["fine"], bkg=b, C=L["C"], E=L["E"])

def pick3(name, dets, t90s, t90, win):
    """3 brightest by net counts in window (D2)."""
    tot = []
    for d in dets:
        s = prep(name, [d], t90s, t90)
        m = (s["t"] >= win[0]) & (s["t"] < win[1])
        tot.append(np.nansum(s["rate"][m] * lc.FINE))
    o = np.argsort(tot)[::-1][:3]
    return [dets[i] for i in o]

A_meta = dict(name="bn251115139", dets=["n6", "n7", "n8"], t90s=-0.512, t90=12.8)
B_meta = dict(name="bn251214377", dets=["n3", "n4"], t90s=-0.512, t90=15.36)
if __name__ == "__main__":
    winA = (A_meta["t90s"] - 0.2 * A_meta["t90"], A_meta["t90s"] + 1.2 * A_meta["t90"])
    A = prep(A_meta["name"], pick3(A_meta["name"], A_meta["dets"], A_meta["t90s"], A_meta["t90"], winA), A_meta["t90s"], A_meta["t90"])
    B = prep(B_meta["name"], B_meta["dets"], B_meta["t90s"], B_meta["t90"])
    res = lc.compare(A, B, winA, A_meta["t90"] / 2, return_best=True)
    t, ar, av, br, bv = res.pop("series")
    # net counts of B in its window (for dimming controls)
    j = (B["t"] >= winA[0] - res["tau"]) & (B["t"] < winA[1] - res["tau"])
    res["B_netcounts"] = float(np.nansum(B["rate"][j] * B["E"][j]))
    res["B_bkgcounts"] = float(np.nansum(B["bkg"][j] * B["E"][j]))
    res["A_netcounts"] = float(np.nansum(ar * lc.FINE))
    res["mu"] = 1 / res["k"]
    # secondary: free stretch s at 256 ms: B(t) = k A(s*(t) + tau)
    fA = interpolate.interp1d(A["t"] + lc.FINE / 2, A["rate"], bounds_error=False, fill_value=0.0)
    fAv = interpolate.interp1d(A["t"] + lc.FINE / 2, A["var"], bounds_error=False, fill_value=np.nan)
    tb = t - res["tau"] + lc.FINE / 2     # B times for the window
    B4 = lc.rebin(br, 4); vB4 = lc.rebin(bv, 4) / 4; tb4 = lc.rebin(tb, 4)
    def chi(p):
        k, s, tau = p
        tt = s * (tb4) + tau
        a = np.array([fA(tt + dx).mean() for dx in (-0.096, -0.032, 0.032, 0.096)]).mean(0) if False else fA(tt)
        va = fAv(tt) / 4
        return np.sum((B4 - k * a) ** 2 / (vB4 + k * k * va))
    best = optimize.minimize(chi, [res["k"], 1.0, res["tau"]], method="Nelder-Mead", options=dict(xatol=1e-5, fatol=1e-4, maxiter=4000))
    # profile error on s
    ss = np.linspace(best.x[1] - 0.1, best.x[1] + 0.1, 81)
    prof = [optimize.minimize(lambda q: chi([q[0], s_, q[1]]), [best.x[0], best.x[2]], method="Nelder-Mead").fun for s_ in ss]
    prof = np.array(prof) - best.fun
    inside = ss[prof <= 1.0]
    res.update(stretch=best.x[1], stretch_lo=inside.min(), stretch_hi=inside.max(), chi_stretch=best.fun)
    res = {k: (float(v) if isinstance(v, (np.floating, float, int, np.integer)) else v) for k, v in res.items()}
    json.dump(res, open("results/t2_target.json", "w"), indent=1)
    np.savez("results/t2_series.npz", t=t, ar=ar, av=av, br=br, bv=bv, k=res["k"], tau=res["tau"])
    for k, v in res.items(): print(k, v)
