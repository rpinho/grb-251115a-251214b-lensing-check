import sys, numpy as np
from astropy.io import fits
from astropy_healpix import HEALPix
import astropy.units as u
from astropy.coordinates import SkyCoord, ICRS
from astropy.table import Table
D = sys.argv[1]
pos = {"LAT(251115A)": (330.18, -9.18), "XRT(251214B)": (330.21069, -9.16291)}
maps = {}
for b in ["bn251115139", "bn251214377"]:
    h = fits.open(f"{D}/glg_healpix_all_{b}.fit"); hd = h[1].header
    p = np.asarray(h[1].data["PROBABILITY"], float).ravel() if "PROBABILITY" in h[1].columns.names else np.asarray(h[1].data.field(0), float).ravel()
    nside = hd["NSIDE"]; order = hd.get("ORDERING", "RING")
    hp = HEALPix(nside=nside, order=order.lower(), frame=ICRS())
    print(b, "nside", nside, order, "sum", p.sum(), "cols", h[1].columns.names, {k: hd.get(k) for k in ["RA_OBJ","DEC_OBJ","ERR_RAD","SYS_ERR","COORDSYS"]})
    o = np.argsort(p)[::-1]; cum = np.cumsum(p[o]); cr = np.empty_like(cum); cr[o] = cum  # credible level of each pixel
    maps[b] = (hp, p, cr)
    for k, (ra, de) in pos.items():
        ip = hp.skycoord_to_healpix(SkyCoord(ra * u.deg, de * u.deg))
        print(f"   {k} lies at credible level {cr[ip]:.3f} of {b} map; 90% area = {np.sum(cr<=0.9)*hp.pixel_area.to(u.deg**2).value:.0f} deg2")
# overlap of the two GBM maps: Bayes-factor style  integral pA*pB / pixarea * 4pi
hpA, pA, crA = maps["bn251115139"]; hpB, pB, crB = maps["bn251214377"]
if hpA.nside == hpB.nside and hpA.order == hpB.order:
    print("4pi*sum(pA*pB)/Npix (coincidence Bayes factor) =", pA.size * np.sum(pA * pB))
    print("joint 90% regions overlap? ", np.any((crA <= 0.9) & (crB <= 0.9)))

# N_pos with the 1.000-deg (GBM-floor) bursts excluded
t = Table.read(f"{D}/cat.ecsv"); e = np.asarray(t["error_radius"], float); mjd = np.asarray(t["trigger_time"], float)
for lab, ok in [("<=1 deg (bundle)", np.isfinite(e) & (e <= 1)), ("<1 deg (drop 1.000 floor)", np.isfinite(e) & (e < 0.999))]:
    ee = e[ok]; mm = mjd[ok]; I, J = np.triu_indices(len(ee), 1); dt = np.abs(mm[J] - mm[I])
    a = np.pi * (ee[I] ** 2 + ee[J] ** 2) / 41252.96
    for cap in (1000, 1e9):
        m = (dt >= 1) & (dt <= cap); print(f"{lab:28s} cap={cap:.0f}: n={ok.sum()} pairs={m.sum()} N_pos={a[m].sum():.3f}")
nm = np.asarray(t["trigger_name"]); 
for pr in [('bn230426853','bn250725077'),('bn180412425','bn200901158'),('bn241223506','bn251118855'),('bn190401139','bn211129410'),('bn120130938','bn140108721')]:
    print(pr, [float(e[nm==x][0]) for x in pr])
