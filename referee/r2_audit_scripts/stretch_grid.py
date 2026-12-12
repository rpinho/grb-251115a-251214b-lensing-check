import sys, numpy as np
sys.path.insert(0, "src")
import lc, t2_target as T
A = T.prep("bn251115139", ["n6","n7","n8"], -0.512, 12.8)
s = np.load("results/t2_series.npz"); t = s["t"]; tau0 = float(s["tau"])
tb4 = lc.rebin(t - tau0, 4) + 0.128; B4 = lc.rebin(s["br"], 4); vB4 = lc.rebin(s["bv"], 4) / 4
tA = A["t"]; ra = np.nan_to_num(A["rate"]); va = np.nan_to_num(A["var"])
edges = np.concatenate([tA, [tA[-1] + lc.FINE]])
cI = np.concatenate([[0], np.cumsum(ra * lc.FINE)]); cV = np.concatenate([[0], np.cumsum(va * lc.FINE**2)])
fI = lambda x: np.interp(x, edges, cI); fV = lambda x: np.interp(x, edges, cV)
def chi_min(sx, tau):
    lo = sx*(tb4-0.128)+tau; hi = sx*(tb4+0.128)+tau; w = hi-lo
    a = (fI(hi)-fI(lo))/w; av = (fV(hi)-fV(lo))/w**2
    k = float(np.sum(B4*a)/np.sum(a*a))
    for _ in range(30):
        wt = 1/(vB4+k*k*av); k = float(np.sum(wt*B4*a)/np.sum(wt*a*a))
    return float(np.sum((B4-k*a)**2/(vB4+k*k*av)))
ss = np.round(np.arange(0.95, 1.08, 0.0025), 4); taus = tau0 + np.arange(-0.6, 0.6001, 0.004)
P = np.array([min(chi_min(x, tt) for tt in taus) for x in ss]); m = P.min()
print("best s", ss[P.argmin()], "chi2min", round(m,2), "n bins", len(B4))
for x in [0.99, 0.9975, 0.9992, 1.0, 1.01, 1.02, 1.03, 1.035, 1.04, 1.045, 1.05]:
    print(x, round(float(np.interp(x, ss, P))-m, 2))
ins = ss[P-m <= 1]; print("dchi2<=1 range", ins.min(), ins.max(), " dchi2<=4 range", ss[P-m<=4].min(), ss[P-m<=4].max())
