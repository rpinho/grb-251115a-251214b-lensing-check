"""Referee's own control null on an 80-burst random subset of the bundle's controls.
(a) controls dimmed to 251214B's net counts on 251214B's background, vs 251115A;
(b) all pairs at native SNR, brighter = template. Own code (myLC), vectorised over lags."""
import sys, csv, glob, json
import numpy as np
from scipy import stats
sys.path.insert(0, sys.argv[1]); import myLC as M
CTL, TGT, OUT = sys.argv[2], sys.argv[3], sys.argv[4]
P_OBS, R_OBS = 0.5549, 0.8422


def vcompare(A, B, win, maxlag):
    t = A["t"]; i0 = int(np.argmin(abs(t - M.DT / 2 - win[0])))
    nb = int(round((win[1] - win[0]) / M.DT)) // 4 * 4; i1 = i0 + nb
    L = int(round(maxlag / M.DT)); S = np.arange(-L, L + 1)
    S = S[(i0 - S >= 0) & (i1 - S <= len(B["rate"]))]
    ar = A["rate"][i0:i1]; av = A["var"][i0:i1]
    if not np.all(np.isfinite(ar)): return None
    idx = np.arange(i0, i1)[None, :] - S[:, None]
    br = B["rate"][idx]; bv = B["var"][idx]
    ok = np.all(np.isfinite(br), 1)
    if not ok.any(): return None
    S, br, bv = S[ok], br[ok], bv[ok]
    A4 = M.reb(ar); vA4 = M.reb(av) / 4
    B4 = br.reshape(len(S), -1, 4).mean(2); vB4 = bv.reshape(len(S), -1, 4).mean(2) / 4
    # profile k on a dense log grid then refine by golden search (independent of bundle's iteration)
    kg = np.exp(np.linspace(np.log(1e-3), np.log(50), 120))
    chi = ((B4[:, None, :] - kg[None, :, None] * A4[None, None, :]) ** 2 /
           (vB4[:, None, :] + kg[None, :, None] ** 2 * vA4[None, None, :])).sum(2)
    jl, jk = np.unravel_index(np.argmin(chi), chi.shape)
    lo, hi = kg[max(jk - 1, 0)], kg[min(jk + 1, len(kg) - 1)]
    f = lambda k: np.sum((B4[jl] - k * A4) ** 2 / (vB4[jl] + k * k * vA4))
    g = (np.sqrt(5) - 1) / 2
    for _ in range(60):
        c, d = hi - g * (hi - lo), lo + g * (hi - lo)
        if f(c) < f(d): hi = d
        else: lo = c
    k = (lo + hi) / 2; c2 = f(k); dof = len(A4) - 2
    s = S[jl]
    fm = (A["nat"][i0:i1] <= 0.0651) & (B["nat"][i0 - s:i1 - s] <= 0.0651)
    b1, v1 = B["rate"][i0 - s:i1 - s], B["var"][i0 - s:i1 - s]
    kk = np.exp(np.linspace(np.log(k / 3), np.log(3 * k), 300))
    c64 = (((b1[None] - kk[:, None] * ar[None]) ** 2 / (v1[None] + kk[:, None] ** 2 * av[None]))[:, fm]).sum(1).min()
    d64 = int(fm.sum()) - 2
    return dict(p256=float(stats.chi2.sf(c2, dof)), r256=float(np.corrcoef(A4, B4[jl])[0, 1]), chi256=float(c2), dof=dof,
                p64=float(stats.chi2.sf(c64, d64)) if d64 > 0 else np.nan, tau=float(s * M.DT), k=float(k))


rows = {r["trigger_name"]: r for r in csv.DictReader(open(sys.argv[5]))}
names = sorted({p.split("_")[3] for p in glob.glob(f"{CTL}/glg_ctime_*.pha")})
bursts = []
for n in names:
    r = rows[n]; t90, t90s = float(r["t90"]), float(r["t90_start"])
    win = (t90s - 0.2 * t90, t90s + 1.2 * t90)
    files = sorted(glob.glob(f"{CTL}/glg_ctime_*_{n}_v*.pha"))
    per = []
    for f in files:
        x = M.net([f], t90s, t90); m = (x["t"] > win[0]) & (x["t"] < win[1])
        per.append((np.nansum(x["rate"][m] * x["E"][m]), f))
    use = [f for _, f in sorted(per, reverse=True)[:3]]
    x = M.net(use, t90s, t90); m = (x["t"] > win[0]) & (x["t"] < win[1])
    x.update(name=n, win=win, t90=t90, net=float(np.nansum(x["rate"][m] * x["E"][m])), files=use)
    if np.isfinite(x["net"]) and x["net"] > 0: bursts.append(x)
print("controls usable:", len(bursts))

A = M.net([f"{TGT}/glg_ctime_{d}_bn251115139_v00.pha" for d in ("n6", "n7", "n8")], -0.512, 12.8)
B = M.net([f"{TGT}/glg_ctime_{d}_bn251214377_v00.pha" for d in ("n3", "n4")], -0.512, 15.36)
winA = (-0.512 - 0.2 * 12.8, -0.512 + 1.2 * 12.8)
o = vcompare(A, B, winA, 6.4); print("target via vcompare:", o)
mB = (B["t"] > winA[0] - o["tau"]) & (B["t"] < winA[1] - o["tau"])
Bnet = float(np.nansum(B["rate"][mB] * B["E"][mB])); print("B net counts", Bnet)

rng = np.random.default_rng(4242)
fa = []
for x in bursts:
    f = min(1.0, Bnet / x["net"])
    src = np.nan_to_num(x["rate"]) * f          # NO clipping of the net source rate
    for rep in range(3):
        mu = np.clip((src + B["bkg"]) * B["E"], 0, None)
        C = rng.poisson(mu).astype(float)
        with np.errstate(divide="ignore", invalid="ignore"):
            Xd = dict(t=B["t"], rate=np.where(B["good"], C / B["E"] - B["bkg"], np.nan), var=np.maximum(C, 1) / B["E"] ** 2,
                      nat=np.maximum(B["nat"], x["nat"]))
        r = vcompare(A, Xd, winA, 6.4)
        if r: fa.append((x["name"], rep, f, r["p256"], r["r256"], r["p64"]))
fa_arr = np.array([(a[3], a[4], a[5]) for a in fa])
pa_obs = (fa_arr[:, 0] >= P_OBS) & (fa_arr[:, 1] >= R_OBS); pa_bar = (fa_arr[:, 0] >= 0.01) & (fa_arr[:, 2] >= 0.01)
print(f"(a) n={len(fa)} as-good-as-observed={pa_obs.sum()} pass-bar={pa_bar.sum()} ({pa_bar.mean():.3f}); max r256 among p256>=0.55: "
      f"{fa_arr[fa_arr[:,0]>=P_OBS,1].max() if (fa_arr[:,0]>=P_OBS).any() else None}")
top = sorted(fa, key=lambda a: -a[4])[:5]; print("(a) top r256:", [(a[0], round(a[3], 3), round(a[4], 3)) for a in top])

pairs = []
nb = len(bursts)
for i in range(nb):
    for j in range(i + 1, nb):
        X, Y = (bursts[i], bursts[j]) if bursts[i]["net"] >= bursts[j]["net"] else (bursts[j], bursts[i])
        r = vcompare(X, Y, X["win"], X["t90"] / 2)
        if r: pairs.append((X["name"], Y["name"], r["p256"], r["r256"], r["p64"], Y["net"] / X["net"], r["tau"]))
P = np.array([(p[2], p[3], p[4]) for p in pairs])
pb_obs = (P[:, 0] >= P_OBS) & (P[:, 1] >= R_OBS); pb_bar = (P[:, 0] >= 0.01) & (P[:, 2] >= 0.01)
print(f"(b) n={len(P)} as-good-as-observed={pb_obs.sum()} ({pb_obs.mean():.4f}); pass-bar={pb_bar.sum()} ({pb_bar.mean():.3f})")
passing = [p for p, m in zip(pairs, pb_obs) if m]
print("(b) passing pairs:", [(a, b, round(p, 3), round(r, 3), round(p64, 3), round(q, 4)) for a, b, p, r, p64, q, _ in passing])

# spectral bar for each pair (browse-table Comp), to test independence of LC and spectral passes
def spec(n):
    r = rows[n]
    try:
        e, ep, en, a, ap, an = (float(r[k]) for k in ["flnc_comp_epeak", "flnc_comp_epeak_pos_err", "flnc_comp_epeak_neg_err", "flnc_comp_index", "flnc_comp_index_pos_err", "flnc_comp_index_neg_err"])
    except ValueError:
        return None
    if not np.all(np.isfinite([e, ep, en, a, ap, an])) or e - en <= 0: return None
    return np.log10(e), (np.log10(e + ep) - np.log10(e - en)) / 2, a, (ap + an) / 2
sp = []
for (a, b, *_), lcob, lcbar in zip(pairs, pb_obs, pb_bar):
    s1, s2 = spec(a), spec(b)
    if s1 and s2:
        ok = abs(s1[0] - s2[0]) / np.hypot(s1[1], s2[1]) <= 2 and abs(s1[2] - s2[2]) / np.hypot(s1[3], s2[3]) <= 2
        sp.append((ok, lcob, lcbar))
sp = np.array(sp, bool)
print(f"spec pass overall {sp[:,0].mean():.3f} (n={len(sp)}); | LC-bar pass {sp[sp[:,2],0].mean():.3f} (n={sp[:,2].sum()}); "
      f"| LC-bar fail {sp[~sp[:,2],0].mean():.3f}; | LC as-good-as-obs {sp[sp[:,1],0].mean() if sp[:,1].any() else float('nan'):.3f} (n={sp[:,1].sum()})")
json.dump(dict(fa=fa, pairs=pairs, files={x["name"]: x["files"] for x in bursts}), open(f"{OUT}/my_null.json", "w"), default=float)
