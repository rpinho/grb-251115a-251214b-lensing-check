import numpy as np, sys
from astropy.table import Table
t = Table.read(sys.argv[1], format="ascii.csv")
e = np.asarray(t["error_radius"], float); mjd = np.asarray(t["trigger_time"], float)
ra = np.asarray(t["ra"], float); de = np.asarray(t["dec"], float); nm = np.asarray(t["trigger_name"]).astype(str)
print("N", len(e), "finite", np.isfinite(e).sum())
u, c = np.unique(np.round(e[np.isfinite(e)], 4), return_counts=True)
print("radii <=1.5 deg value:count (count>=3):", [(float(a), int(b)) for a, b in zip(u, c) if a <= 1.5 and b >= 3])
for lo, hi in [(0, 1e-3), (1e-3, 0.01), (0.01, 0.1), (0.1, 0.5), (0.5, 0.999), (0.999, 1.0001), (1.0001, 1.5)]:
    print(f"({lo},{hi}] n=", int(((e > lo) & (e <= hi)).sum()))
def npos(mask, cap):
    ee, mm = e[mask], mjd[mask]
    dt = np.abs(mm[None, :] - mm[:, None]); p = np.triu((dt >= 1) & (dt <= cap), 1)
    return float((np.pi * (ee[:, None] ** 2 + ee[None, :] ** 2) / 41252.96)[p].sum()), int(p.sum())
def novl(mask, cap):
    ee, mm, r, d = e[mask], mjd[mask], np.radians(ra[mask]), np.radians(de[mask])
    dt = np.abs(mm[None, :] - mm[:, None]); p = np.triu((dt >= 1) & (dt <= cap), 1)
    cs = np.sin(d[:, None]) * np.sin(d[None, :]) + np.cos(d[:, None]) * np.cos(d[None, :]) * np.cos(r[:, None] - r[None, :])
    s = np.degrees(np.arccos(np.clip(cs, -1, 1)))
    o = p & (s <= np.hypot(ee[:, None], ee[None, :]))
    n = nm[mask]; return [(n[i], n[j]) for i, j in zip(*np.where(o))]
f = np.isfinite(e)
for lab, m in [("<=1.0 (R0)", f & (e <= 1.0)), ("<0.999 (D6)", f & (e < 0.999))]:
    for cap in (1000, 1e9):
        print(lab, "cap", cap, "N_pos, npairs =", npos(m, cap), "overlaps:", novl(m, cap))
m = f & (e < 0.999)
print("n in D6 sample", m.sum())
np.save("out/d6mask.npy", m)
