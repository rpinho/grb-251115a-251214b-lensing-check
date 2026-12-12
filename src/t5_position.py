"""T5(d) positional trials + T1 numbers."""
import json, numpy as np
from astropy.table import Table
t = Table.read("raw/fermi/fermigbrst.csv")
e = np.asarray(t["error_radius"], float); ra = np.radians(np.asarray(t["ra"], float)); de = np.radians(np.asarray(t["dec"], float))
mjd = np.asarray(t["trigger_time"], float)
import os
_ls = json.load(open("results/locsrc_floor.json")) if os.path.exists("results/locsrc_floor.json") else {}
_floor_nongbm = np.array([("GBM" not in str(_ls.get(str(n), "GBM"))) for n in t["trigger_name"]])
m = np.isfinite(e) & ((e < 0.999) | ((e >= 0.999) & (e <= 1.001) & _floor_nongbm))   # D6+D7: drop GBM-only floor, keep non-GBM LOC_SRC
ra, de, e, mjd, nm = ra[m], de[m], e[m], mjd[m], np.asarray(t["trigger_name"])[m]
o = np.argsort(mjd); ra, de, e, mjd, nm = ra[o], de[o], e[o], mjd[o], nm[o]
N = len(e)
dt = mjd[None, :] - mjd[:, None]
pair = (dt >= 1) & (dt <= 1000)
area = np.pi * (e[:, None] ** 2 + e[None, :] ** 2) / 41252.96
Npos = float(area[pair].sum())
cs = np.sin(de[:, None]) * np.sin(de[None, :]) + np.cos(de[:, None]) * np.cos(de[None, :]) * np.cos(ra[:, None] - ra[None, :])
sep = np.degrees(np.arccos(np.clip(cs, -1, 1)))
ov = pair & (sep <= np.sqrt(e[:, None] ** 2 + e[None, :] ** 2))
ii, jj = np.where(ov)
# tightness: pairs at least as tight as target (combined radius <= target's 0.36 deg)
comb = np.sqrt(e[:, None] ** 2 + e[None, :] ** 2)
tight = pair & (comb <= 0.3601)
Npos_tight = float(area[tight].sum())
ov_tight = ov & tight
# T1 numbers. GBM radii are 68% containment radii (r68); 90% = 1.42 r68 for a 2D Gaussian (referee m1).
def angsep(a1, d1, a2, d2):
    a1, d1, a2, d2 = map(np.radians, (a1, d1, a2, d2))
    return np.degrees(np.arccos(np.sin(d1) * np.sin(d2) + np.cos(d1) * np.cos(d2) * np.cos(a1 - a2)))
lat = (330.18, -9.18, 0.36); xrt = (330.21069, -9.16291); uvot = (330.21053, -9.16290); src4 = (330.2127, -9.1608, 14.1 / 3600)
gbmA = (334.5, -4.5, 4.1); gbmB = (329.6, -18.5, 9.3)
res = dict(
    n_well_localised=N, n_pairs_1to1000d=int(pair.sum()),
    N_pos_expected=Npos, n_overlapping_pairs=int(ov.sum()),
    N_pos_expected_tight=Npos_tight, n_pairs_tight=int(tight.sum()), n_overlapping_tight=int(ov_tight.sum()),
    overlapping_tight_examples=[(str(nm[a]), str(nm[b]), float(mjd[b] - mjd[a]), float(sep[a, b]), float(comb[a, b])) for a, b in zip(*np.where(ov_tight))][:20],
    T1_sep_251214B_from_LAT_deg=float(angsep(*lat[:2], *xrt)), T1_LAT_r90_deg=lat[2],
    T1_sep_251214B_from_Src4_arcsec=float(angsep(*src4[:2], *xrt) * 3600), T1_Src4_r90_arcsec=14.1,
    T1_GBM_sep_deg=float(angsep(*gbmA[:2], *gbmB[:2])),
    T1_GBM_comb1sig_deg=float(np.sqrt(gbmA[2] ** 2 + 3.7 ** 2 + gbmB[2] ** 2 + 3.7 ** 2)),
    T1_GBM_comb90_deg_gauss=float(2.146 * np.sqrt(gbmA[2] ** 2 + 3.7 ** 2 + gbmB[2] ** 2 + 3.7 ** 2)),
    T1_GBM_comb90_deg=float(1.42 * np.sqrt(gbmA[2] ** 2 + 3.7 ** 2 + gbmB[2] ** 2 + 3.7 ** 2)),
    T1_GBM_A_offset_from_LAT_deg=float(angsep(*gbmA[:2], *lat[:2])), T1_GBM_B_offset_from_XRT_deg=float(angsep(*gbmB[:2], *xrt)),
    T1_area_fraction_LAT=float(np.pi * 0.36 ** 2 / 41252.96),
)
res["T1"] = "PASS" if (res["T1_sep_251214B_from_LAT_deg"] <= 0.36 and res["T1_GBM_sep_deg"] <= res["T1_GBM_comb90_deg"]) else "FAIL"
json.dump(res, open("results/t5_position.json", "w"), indent=1, default=str); print(json.dumps({k: v for k, v in res.items() if k != 'overlapping_tight_examples'}, indent=1))
print(res["overlapping_tight_examples"])
