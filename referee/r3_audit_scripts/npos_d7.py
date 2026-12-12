"""R3 referee: independent N_pos for the D7 sample. Usage: python -I npos_d7.py fermigbrst.vot locsrc_floor.json"""
import sys, json, numpy as np
from astropy.io.votable import parse_single_table
from scipy.stats import poisson
t = parse_single_table(sys.argv[1]).to_table()
ls = json.load(open(sys.argv[2]))
nm = np.array([str(x) for x in t["trigger_name"]]); e = np.ma.filled(np.ma.asarray(t["error_radius"], float), np.nan)
mjd = np.asarray(t["trigger_time"], float); ra = np.radians(np.asarray(t["ra"], float)); de = np.radians(np.asarray(t["dec"], float))
print("rows", len(nm))
floor = np.isclose(e, 1.0, atol=1e-3)
print("floor bursts", floor.sum(), "in json", len(ls), "set equal:", set(nm[floor]) == set(ls))
nongbm_floor = np.array([floor[i] and ("GBM" not in ls.get(nm[i], "GBM").upper()) for i in range(len(nm))])
print("non-GBM floor:", list(zip(nm[nongbm_floor], [ls[n] for n in nm[nongbm_floor]], e[nongbm_floor])))
for lab, m in [("D6 (<0.999)", np.isfinite(e) & (e < 0.999)), ("D7", np.isfinite(e) & ((e < 0.999) | nongbm_floor)),
               ("D7 minus bn241223506 extras (only LAT one)", np.isfinite(e) & ((e < 0.999) | (nm == "bn241223506")))]:
    ee, mm, r, d, n = e[m], mjd[m], ra[m], de[m], nm[m]
    dt = np.abs(mm[None, :] - mm[:, None])
    cs = np.sin(d[:, None]) * np.sin(d[None, :]) + np.cos(d[:, None]) * np.cos(d[None, :]) * np.cos(r[:, None] - r[None, :])
    s = np.degrees(np.arccos(np.clip(cs, -1, 1))); comb = np.hypot(ee[:, None], ee[None, :])
    A = np.pi * comb ** 2 / 41252.96
    for cap in (1000, np.inf):
        p = np.triu((dt >= 1) & (dt <= cap), 1)
        o = p & (s <= comb)
        Np = A[p].sum()
        print(f"{lab:45s} N={m.sum()} cap={cap} pairs={p.sum()} N_pos={Np:.6f} overlaps={o.sum()} {[(n[i], n[j]) for i, j in zip(*np.where(o))]} P(>=obs)={poisson.sf(o.sum()-1, Np):.3f}")
    if lab == "D7":
        p = np.triu((dt >= 1) & (dt <= 1000), 1)
        contrib = {n[i]: (A[i][p[i]].sum() + A[:, i][p[:, i]].sum()) for i in np.where(nongbm_floor[m])[0]}
        print("capped N_pos contribution of 8 restored bursts:", {k: round(v, 4) for k, v in contrib.items()}, "sum", round(sum(contrib.values()), 4))
