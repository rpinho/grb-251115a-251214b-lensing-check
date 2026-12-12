import sys, numpy as np
from scipy import integrate
from astropy.table import Table

# ---------- T4: own SIS calculation, own distance integrals (no astropy cosmology) ----------
c = 299792.458; H0 = 70.0; Om = 0.3; DH = c / H0  # Mpc
Mpc_s = 3.0856775814913673e19 / c  # Mpc in light-seconds -> seconds per (Mpc/c)
def Dc(z):
    return DH * integrate.quad(lambda x: 1 / np.sqrt(Om * (1 + x) ** 3 + 1 - Om), 0, z)[0]
def DA(z1, z2=None):
    if z2 is None: return Dc(z1) / (1 + z1)
    return (Dc(z2) - Dc(z1)) / (1 + z2)
r = 2.64
def delay(sig, zL, zS):
    DL, DS, DLS = DA(zL), DA(zS), DA(zL, zS)
    thE = 4 * np.pi * (sig / c) ** 2 * DLS / DS
    y = (r - 1) / (r + 1)                  # beta/thetaE for SIS flux ratio r = (1+y)/(1-y)
    dt = (1 + zL) / 2 * DL * DS / DLS * Mpc_s * (4 * y * thE ** 2)   # seconds
    return dt / 86400, np.degrees(thE) * 3600
print("check flux-ratio identity: (1+y)/(1-y) =", (1 + (r - 1) / (r + 1)) / (1 - (r - 1) / (r + 1)))
zLs = np.arange(0.1, 1.5001, 0.05)
rows = []
for zL in zLs:
    for zS in np.arange(zL + 0.2, 6.0001, 0.1):
        # dt scales as sig^4: compute at sig=200, then scale
        d200, th200 = delay(200.0, zL, zS)
        for sig in np.arange(100, 401, 10):
            rows.append((sig, zL, zS, d200 * (sig / 200) ** 4))
R = np.array(rows)
inb = (R[:, 0] >= 150) & (R[:, 0] <= 350)
print("dt range sigma150-350: %.3f - %.1f d" % (R[inb, 3].min(), R[inb, 3].max()))
print("dt range sigma100-400: %.3f - %.1f d" % (R[:, 3].min(), R[:, 3].max()))
near = np.abs(R[:, 3] - 29.235) / 29.235 < 0.05
print("sigma (10 km/s grid) within 5%% of 29.235 d: %d - %d" % (R[near, 0].min(), R[near, 0].max()))
# exact sigma needed over continuous grid (sigma = 200*(29.235/d200)^(1/4))
sig_need = []
for zL in zLs:
    for zS in np.arange(zL + 0.2, 6.0001, 0.1):
        d200, _ = delay(200.0, zL, zS); sig_need.append(200 * (29.235 / d200) ** 0.25)
print("exact sigma needed over grid: %.1f - %.1f km/s" % (min(sig_need), max(sig_need)))
for zS in (1.5, 2.0, 3.0):
    d200, th200 = delay(200.0, 0.702, zS); s = 200 * (29.235 / d200) ** 0.25
    th = th200 * (s / 200) ** 2
    print(f"zL=0.702 zS={zS}: sigma={s:.1f} km/s thetaE={th:.3f}\" image sep 2thetaE={2*th:.3f}\"  (SIS sep = 2 thetaE exactly)")

# ---------- T5(d): own N_pos ----------
t = Table.read(sys.argv[1])
e = np.asarray(t["error_radius"], float); ok = np.isfinite(e) & (e <= 1.0)
mjd = np.asarray(t["trigger_time"], float)[ok]; ee = e[ok]
ra = np.radians(np.asarray(t["ra"], float)[ok]); de = np.radians(np.asarray(t["dec"], float)[ok]); nm = np.asarray(t["trigger_name"])[ok]
print("bursts with error_radius <= 1 deg:", ok.sum(), " of", len(t))
print("error radius histogram (deg): ", np.histogram(ee, bins=[0, 0.01, 0.1, 0.2, 0.4, 0.6, 0.8, 1.0001])[0])
SKY = 4 * np.pi * (180 / np.pi) ** 2
tot = {}
for cap in (1000, None):
    n = 0; s = 0.0; nov = 0; ovl = []
    for i in range(len(ee)):
        dt = mjd - mjd[i]
        m = dt >= 1
        if cap: m &= dt <= cap
        n += m.sum(); s += np.sum(np.pi * (ee[i] ** 2 + ee[m] ** 2)) / SKY
        cs = np.sin(de[i]) * np.sin(de[m]) + np.cos(de[i]) * np.cos(de[m]) * np.cos(ra[i] - ra[m])
        sep = np.degrees(np.arccos(np.clip(cs, -1, 1)))
        hit = sep <= np.hypot(ee[i], ee[m])
        nov += hit.sum(); ovl += [(nm[i], x) for x in nm[m][hit]]
    print(f"cap={cap}: pairs={n} N_pos={s:.3f} overlaps={nov} {ovl}")
# contribution split: pairs where max radius > 0.36 (looser than target) vs tight
mtgt = np.isin(nm, ["bn251115139", "bn251214377"])
print("target radii:", list(zip(nm[mtgt], ee[mtgt])))
# How much of N_pos is from pairs where the *combined* radius exceeds the target's 0.36 deg?
I, J = np.triu_indices(len(ee), 1)
dt = np.abs(mjd[J] - mjd[I]); m = (dt >= 1) & (dt <= 1000)
comb = np.hypot(ee[I], ee[J])[m]; area = np.pi * comb ** 2 / SKY
print("N_pos from pairs with comb radius <= 0.36: %.3f ; > 0.36: %.3f" % (area[comb <= 0.3601].sum(), area[comb > 0.3601].sum()))
# Year distribution of the <=1 deg sample (Swift/LAT era); note Swift-only bursts not in fermigbrst
yrs = np.array([int("20" + x[2:4]) for x in nm]); print("per year:", dict(zip(*np.unique(yrs, return_counts=True))))
