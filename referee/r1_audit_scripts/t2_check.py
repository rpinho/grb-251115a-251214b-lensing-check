import sys, json
import numpy as np
sys.path.insert(0, sys.argv[1])  # scripts dir
import myLC as M

D = sys.argv[2]  # data dir
fa = lambda d: f"{D}/glg_ctime_{d}_bn251115139_v00.pha"
fb = lambda d: f"{D}/glg_ctime_{d}_bn251214377_v00.pha"
print("energy range ch1-4:", M.read(fa("n6"))[4], M.read(fb("n3"))[4])

t90sA, t90A, t90sB, t90B = -0.512, 12.8, -0.512, 15.36
win = (t90sA - 0.2 * t90A, t90sA + 1.2 * t90A)

# per-detector net counts in window
for nm, f, dets, ts, tt in [("A", fa, ["n6", "n7", "n8", "n9"], t90sA, t90A), ("B", fb, ["n3", "n4", "n5"], t90sB, t90B)]:
    for d in dets:
        x = M.net([f(d)], ts, tt)
        m = (x["t"] > win[0]) & (x["t"] < win[1])
        print(nm, d, "net counts in window %.0f" % np.nansum(x["rate"][m] * x["E"][m]),
              "bkg counts %.0f" % np.nansum(x["bkg"][m] * x["E"][m]))

res = {}
for lab, da, db, order, wins in [
    ("frozen: A n678, B n34, poly2", ["n6", "n7", "n8"], ["n3", "n4"], 2, None),
    ("poly1", ["n6", "n7", "n8"], ["n3", "n4"], 1, None),
    ("poly0 pre-only [-60,-5]", ["n6", "n7", "n8"], ["n3", "n4"], 0, [(-60, -5)]),
    ("poly2 wide [-90,-10]+[T90e+20,T90e+150]", ["n6", "n7", "n8"], ["n3", "n4"], 2, "wide"),
    ("B n3+n4+n5", ["n6", "n7", "n8"], ["n3", "n4", "n5"], 2, None),
    ("A n7+n8 only", ["n7", "n8"], ["n3", "n4"], 2, None),
]:
    wA = wB = wins
    if wins == "wide":
        wA = [(-90, -10), (t90sA + t90A + 20, t90sA + t90A + 150)]
        wB = [(-90, -10), (t90sB + t90B + 20, t90sB + t90B + 150)]
    A = M.net([fa(d) for d in da], t90sA, t90A, order, wA)
    B = M.net([fb(d) for d in db], t90sB, t90B, order, wB)
    o = M.compare(A, B, win, t90A / 2)
    print(f"{lab:45s} chi256={o['chi256']:.1f}/{o['dof256']} p256={o['p256']:.3f} r256={o['r256']:.3f} "
          f"tau={o['tau']:+.3f} k={o['k']:.4f} mu={1/o['k']:.2f} | chi64={o['chi64']:.1f}/{o['dof64']} p64={o['p64']:.3f}")
    res[lab] = {k: v for k, v in o.items() if not isinstance(v, np.ndarray)}
    if lab.startswith("frozen"):
        np.savez(sys.argv[3] + "/my_t2_series.npz", A4=o["A4"], vA4=o["vA4"], B4=o["B4"], vB4=o["vB4"], k=o["k"], tau=o["tau"])
        # chi2 vs lag profile at fixed best k scan
        As, Bs = A, B
json.dump(res, open(sys.argv[3] + "/my_t2.json", "w"), indent=1)

# stretch check (secondary): B(t) = k * A(s*t + tau) with A integrated properly over 256 ms bins
A = M.net([fa(d) for d in ["n6", "n7", "n8"]], t90sA, t90A)
B = M.net([fb(d) for d in ["n3", "n4"]], t90sB, t90B)
o = M.compare(A, B, win, t90A / 2)
from scipy import optimize, stats
tA = A["t"]; rA = np.nan_to_num(A["rate"]); vA = np.nan_to_num(A["var"])
cumR = np.concatenate([[0], np.cumsum(rA * M.DT)]); cumV = np.concatenate([[0], np.cumsum(vA * M.DT ** 2)])
edgesA = np.concatenate([tA - M.DT / 2, [tA[-1] + M.DT / 2]])
# B 256 ms bins in B's own time: window shifted by -tau
i0 = int(np.argmin(abs(B["t"] - M.DT / 2 - (win[0] - o["tau"]))))
nb = int(round((win[1] - win[0]) / M.DT)) // 4 * 4
bt = B["t"][i0:i0 + nb]
Bl = bt[::4] - M.DT / 2; Bh = Bl + 0.256
B4 = M.reb(B["rate"][i0:i0 + nb]); vB4 = M.reb(B["var"][i0:i0 + nb]) / 4

def Aint(lo, hi):
    R = np.interp(lo, edgesA, cumR); R2 = np.interp(hi, edgesA, cumR)
    V = np.interp(lo, edgesA, cumV); V2 = np.interp(hi, edgesA, cumV)
    w = hi - lo
    return (R2 - R) / w, (V2 - V) / w ** 2

def chi(p):
    k, s, tau = p
    a, va = Aint(s * Bl + tau, s * Bh + tau)   # mean A rate over the mapped interval
    return np.sum((B4 - k * a) ** 2 / (vB4 + k * k * va))

best1 = optimize.minimize(lambda q: chi([q[0], 1.0, q[1]]), [o["k"], o["tau"]], method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-6))
best = min([optimize.minimize(chi, [o["k"], s0, o["tau"]], method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-6, maxiter=8000))
            for s0 in (0.97, 1.0, 1.03, 1.05)], key=lambda r: r.fun)
ss = np.linspace(0.95, 1.10, 61)
prof = np.array([min(optimize.minimize(lambda q: chi([q[0], s_, q[1]]), [best.x[0], t0], method="Nelder-Mead").fun
                     for t0 in (best.x[2] - 0.1, best.x[2], best.x[2] + 0.1)) for s_ in ss])
inside = ss[prof - prof.min() <= 1]
print(f"stretch (integrated A): s=1 chi={best1.fun:.2f}; best s={best.x[1]:.4f} chi={best.fun:.2f}; dchi2(s=1)={best1.fun-best.fun:.2f}; "
      f"1sig profile [{inside.min():.4f},{inside.max():.4f}]; profile min at s={ss[np.argmin(prof)]:.4f}")
