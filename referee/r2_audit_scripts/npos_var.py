import numpy as np
from astropy.io.votable import parse_single_table
from astropy.table import Table
L = parse_single_table('dl/fermilgrb.vot').to_table(); t = Table.read('dl/fermigbrst.csv', format='ascii.csv')
lt = np.asarray(L['time'], float); lr = np.asarray(L['error_radius'], float)
lra = np.asarray(L['ra'], float); lde = np.asarray(L['dec'], float)
e = np.asarray(t['error_radius'], float).copy(); mj = np.asarray(t['trigger_time'], float); nm = np.asarray(t['trigger_name']).astype(str)
ra = np.asarray(t['ra'], float).copy(); de = np.asarray(t['dec'], float).copy()
def npos(m, cap, e=e, ra=ra, de=de):
    ee, mm = e[m], mj[m]; r, d = np.radians(ra[m]), np.radians(de[m])
    dt = np.abs(mm[None, :] - mm[:, None]); p = np.triu((dt >= 1) & (dt <= cap), 1)
    cs = np.sin(d[:, None]) * np.sin(d[None, :]) + np.cos(d[:, None]) * np.cos(d[None, :]) * np.cos(r[:, None] - r[None, :])
    s = np.degrees(np.arccos(np.clip(cs, -1, 1))); o = p & (s <= np.hypot(ee[:, None], ee[None, :]))
    n = nm[m]
    return round(float((np.pi * (ee[:, None] ** 2 + ee[None, :] ** 2) / 41252.96)[p].sum()), 3), [(n[i], n[j]) for i, j in zip(*np.where(o))]
base = e < 0.999
print("D6", npos(base, 1000)[0], npos(base, 1e9)[0])
m1 = base | (nm == 'bn241223506')
print("D6 + bn241223506 (LAT, 1.0)", npos(m1, 1000), npos(m1, 1e9))
fl = np.abs(e - 1) < 1e-4
e2, ra2, de2 = e.copy(), ra.copy(), de.copy(); add = []
for i in np.where(fl)[0]:
    k = np.argmin(np.abs(lt - mj[i]))
    if abs(lt[k] - mj[i]) * 86400 < 120 and lr[k] <= 1.0:
        e2[i], ra2[i], de2[i] = lr[k], lra[k], lde[k]; add.append(nm[i])
m2 = m1 | np.isin(nm, add)
print("n added from LAT cat (r<=1):", len(add))
print("D6 + LAT-cat positions for 1.000 bursts", npos(m2, 1000, e2, ra2, de2), npos(m2, 1e9, e2, ra2, de2)[0])
