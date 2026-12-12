"""T4: SIS time delay for flux ratio r=2.64 over sigma, zL, zS grid (FREEZE)."""
import json, numpy as np
from astropy.cosmology import FlatLambdaCDM
import astropy.units as u, astropy.constants as K
cos = FlatLambdaCDM(H0=70, Om0=0.3)
r = 2.64; c = K.c.to(u.km / u.s).value
def dt_days(sig, zL, zS):
    DL = cos.angular_diameter_distance(zL); DS = cos.angular_diameter_distance(zS)
    DLS = cos.angular_diameter_distance_z1z2(zL, zS)
    thE = 4 * np.pi * (sig / c) ** 2 * (DLS / DS).value
    dt = (1 + zL) / (2 * K.c) * (DL * DS / DLS) * 4 * thE ** 2 * (r - 1) / (r + 1)
    return dt.to(u.day).value, np.degrees(thE) * 3600
rows = []
for zL in np.arange(0.1, 1.51, 0.05):
    for zS in np.arange(zL + 0.2, 6.01, 0.1):
        for sig in np.arange(100, 401, 10):
            d, th = dt_days(sig, zL, zS); rows.append((sig, zL, zS, d, th))
R = np.array(rows)
inb = (R[:, 0] >= 150) & (R[:, 0] <= 350)
res = dict(
    dt_range_sigma150_350=[float(R[inb, 3].min()), float(R[inb, 3].max())],
    dt_range_sigma100_400=[float(R[:, 3].min()), float(R[:, 3].max())],
    sigma_needed_29d_range=[float(R[np.abs(R[:, 3] - 29.235) / 29.235 < 0.05, 0].min()), float(R[np.abs(R[:, 3] - 29.235) / 29.235 < 0.05, 0].max())],
)
# claimed configuration zL=0.702: sigma needed for 29.235 d at zS = 1.5, 2, 3
for zS in (1.5, 2.0, 3.0):
    ss = np.linspace(100, 400, 3001); d = np.array([dt_days(s, 0.702, zS)[0] for s in ss])
    i = np.argmin(abs(d - 29.235)); res[f"sigma_for_29d_zL0.702_zS{zS}"] = float(ss[i]); res[f"thetaE_arcsec_zS{zS}"] = float(dt_days(ss[i], 0.702, zS)[1])
    res[f"image_sep_arcsec_zS{zS}"] = 2 * res[f"thetaE_arcsec_zS{zS}"]
res["T4"] = "PASS" if res["dt_range_sigma150_350"][0] <= 29.235 <= res["dt_range_sigma150_350"][1] else "FAIL"
res["leading_image_brighter"] = True   # 251115A (first) is brighter: SIS minimum image leads
json.dump(res, open("results/t4_delay.json", "w"), indent=1); print(json.dumps(res, indent=1))
