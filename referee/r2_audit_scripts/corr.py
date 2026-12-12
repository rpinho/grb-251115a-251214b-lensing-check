import numpy as np, csv, json, itertools
rows = list(csv.DictReader(open("results/controls.csv")))
t90 = np.array([float(r["t90"]) for r in rows]); N = len(rows)
fb = np.load("results/t5_null_arrays.npz")["fb"]
I, J = fb[:, 7].astype(int), fb[:, 8].astype(int); ratio = fb[:, 6]
best = None
for s1, s2 in itertools.combinations(range(N), 2):
    keep = np.array([k for k in range(N) if k not in (s1, s2)])
    tt = t90[keep]; rr = np.maximum(tt[I], tt[J]) / np.minimum(tt[I], tt[J])
    if np.allclose(rr, ratio, rtol=1e-9):
        best = keep; print("skipped rows", s1, s2, rows[s1]["trigger_name"], rows[s2]["trigger_name"]); break
names = [rows[k]["trigger_name"] for k in best]
def spec(r):
    try:
        v = [float(r[k]) for k in ["flnc_comp_epeak","flnc_comp_epeak_pos_err","flnc_comp_epeak_neg_err","flnc_comp_index","flnc_comp_index_pos_err","flnc_comp_index_neg_err"]]
    except ValueError: return None
    e, ep, en, a, ap, an = v
    if not np.all(np.isfinite(v)) or e <= 0 or e - en <= 0: return None
    return np.log10(e), (np.log10(e+ep)-np.log10(e-en))/2, a, (ap+an)/2
S = {r["trigger_name"]: spec(r) for r in rows}
zero = [n for n, s in S.items() if s is not None and (s[1] == 0 or s[3] == 0)]
print("controls with zero spectral error:", zero)
p256, r256, p64 = fb[:, 0], fb[:, 1], fb[:, 2]
pobs, robs = 0.5519532100464393, 0.8422175268107812
lcobs = (p256 >= pobs) & (r256 >= robs); lcbar = (p256 >= 0.01) & (p64 >= 0.01)
sp = np.full(len(fb), np.nan)
with np.errstate(all="ignore"):
    for q in range(len(fb)):
        u, v = S[names[I[q]]], S[names[J[q]]]
        if u is None or v is None: continue
        sp[q] = float(abs(u[0]-v[0])/np.hypot(u[1],v[1]) <= 2 and abs(u[2]-v[2])/np.hypot(u[3],v[3]) <= 2)
hs = np.isfinite(sp)
print("n_with_spec", hs.sum(), "LCobs&hs", (lcobs&hs).sum(), "joint", np.nansum(sp[lcobs&hs]), "joint_rate", np.nansum(sp[lcobs&hs])/hs.sum())
print("spec|LCbar pass", np.nanmean(sp[hs&lcbar]), "spec|LCbar fail", np.nanmean(sp[hs&~lcbar]))
print("spec|LCobs pass", np.nanmean(sp[hs&lcobs]), "spec overall in LC null pairs", np.nanmean(sp[hs]))
print("LCobs rate among hs", (lcobs&hs).sum()/hs.sum())
jp = np.where(lcobs & hs & (sp == 1))[0]
print("joint-passing pairs:", [(names[I[q]], names[J[q]]) for q in jp])
lp = np.where(lcobs)[0]
from collections import Counter
c = Counter([names[I[q]] for q in lp] + [names[J[q]] for q in lp]); print("distinct bursts in 48 LCobs passes:", len(c), c.most_common(8))
c2 = Counter([names[I[q]] for q in jp] + [names[J[q]] for q in jp]); print("bursts in joint passes:", c2.most_common())
from scipy.stats import poisson, beta
k = int(np.nansum(sp[lcobs&hs])); n = int(hs.sum())
print("joint rate 95% CI", beta.ppf(0.025, k, n-k+1), beta.ppf(0.975, k+1, n-k))
