"""T2 secondary: free time-stretch s, with A integrated over B's 256 ms bins (referee m2). Writes into results/t2_target.json."""
import sys, json, numpy as np
sys.path.insert(0, "src")
import lc, t2_target as T
from scipy import optimize, interpolate
A = T.prep("bn251115139", ["n6", "n7", "n8"], -0.512, 12.8)
s = np.load("results/t2_series.npz"); t = s["t"]; tau0 = float(s["tau"]); k0 = float(s["k"])
tb4 = lc.rebin(t - tau0, 4) + 0.128; B4 = lc.rebin(s["br"], 4); vB4 = lc.rebin(s["bv"], 4) / 4
tA = A["t"]; ra = np.nan_to_num(A["rate"]); va = np.nan_to_num(A["var"])
edges = np.concatenate([tA, [tA[-1] + lc.FINE]])
fI = interpolate.interp1d(edges, np.concatenate([[0], np.cumsum(ra * lc.FINE)]))
fV = interpolate.interp1d(edges, np.concatenate([[0], np.cumsum(va * lc.FINE ** 2)]))
def chi(p):
    k, sx, tau = p; lo = sx * (tb4 - 0.128) + tau; hi = sx * (tb4 + 0.128) + tau; w = hi - lo
    return np.sum((B4 - k * (fI(hi) - fI(lo)) / w) ** 2 / (vB4 + k * k * (fV(hi) - fV(lo)) / w ** 2))
def prof(x):
    return min(optimize.minimize(lambda q: chi([q[0], x, q[1]]), [k0, tt], method="Nelder-Mead").fun for tt in np.arange(tau0 - 0.5, tau0 + 0.51, 0.05))
ss = np.round(np.arange(0.90, 1.101, 0.0025), 4); P = np.array([prof(x) for x in ss]); m = P.min()
inside = ss[P - m <= 1]
best = float(ss[P.argmin()]); lo, hi = float(inside.min()), float(inside.max()); d1 = float(P[np.isclose(ss, 1.0)][0] - m)
sig = max(hi - best, best - lo, 0.0025)
r = json.load(open("results/t2_target.json"))
r.update(stretch=best, stretch_lo=lo, stretch_hi=hi, dchi2_stretch1=d1,
         stretch_tension_vs_skydex_sigma=float(np.sqrt(max(np.interp(0.9992, ss, P) - m, 0))),   # profile Delta chi2 at Skydex's s (its own +-0.0015 is negligible here)
         stretch_tension_local_curvature_sigma=float(abs(best - 0.9992) / np.hypot(sig, 0.0015)),   # unreliable: profile is not parabolic
         stretch_profile=[[float(a), float(b - m)] for a, b in zip(ss, P)])
json.dump(r, open("results/t2_target.json", "w"), indent=1)
print({k: r[k] for k in ["stretch", "stretch_lo", "stretch_hi", "dchi2_stretch1", "stretch_tension_vs_skydex_sigma"]})
