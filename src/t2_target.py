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
    exact = lc.compare(A, B, winA, A_meta["t90"] / 2, return_best=True)
    t, ar, av, br, bv = exact.pop("series")
    res = lc.compare_fast(A, B, winA, A_meta["t90"] / 2)
    res["crosscheck_exact"] = {k: float(v) for k, v in exact.items()}
    # net counts of B in its window (for dimming controls)
    j = (B["t"] >= winA[0] - res["tau"]) & (B["t"] < winA[1] - res["tau"])
    res["B_netcounts"] = float(np.nansum(B["rate"][j] * B["E"][j]))
    res["B_bkgcounts"] = float(np.nansum(B["bkg"][j] * B["E"][j]))
    res["A_netcounts"] = float(np.nansum(ar * lc.FINE))
    res["mu"] = 1 / res["k"]
    res = {k: (float(v) if isinstance(v, (np.floating, float, int, np.integer)) else v) for k, v in res.items()}
    res['leading_image_brighter'] = bool(res['k'] < 1)   # B = k*A with k<1: the later burst is fainter (m6)
    json.dump(res, open("results/t2_target.json", "w"), indent=1)
    np.savez("results/t2_series.npz", t=t, ar=ar, av=av, br=br, bv=bv, k=res["k"], tau=res["tau"])
    for k, v in res.items(): print(k, v)
