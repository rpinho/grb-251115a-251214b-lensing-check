import json, csv, numpy as np
from astropy.table import Table
r = json.load(open("results/t5_null.json")); t3 = json.load(open("results/t3_spectrum.json"))
A = t3["bn251115139"]; lA = np.log10(A["epeak"]); sA = (np.log10(A["epeak"] + A["epeak_pos"]) - np.log10(A["epeak"] - A["epeak_neg"])) / 2
aA = A["alpha"]; saA = (A["alpha_pos"] + A["alpha_neg"]) / 2
sB, saB = 0.305, 0.097
x = []
for row in csv.DictReader(open("results/controls.csv")):
    try: e, a = float(row["flnc_comp_epeak"]), float(row["flnc_comp_index"])
    except ValueError: continue
    if np.isfinite(e) and e > 0 and np.isfinite(a): x.append((np.log10(e), a))
x = np.array(x)
ok = (np.abs(x[:, 0] - lA) / np.hypot(sA, sB) <= 2) & (np.abs(x[:, 1] - aA) / np.hypot(saA, saB) <= 2)
f_spec_t = float(ok.mean())
# s2 positional trials without 1000 d cap
t = Table.read("raw/fermi/fermigbrst.csv"); e = np.asarray(t["error_radius"], float); m = (e <= 1) & np.isfinite(e)
e = e[m]; mjd = np.asarray(t["trigger_time"], float)[m]
dt = np.abs(mjd[None, :] - mjd[:, None]); pair = np.triu(dt >= 1, 1)
Npos_all = float((np.pi * (e[:, None] ** 2 + e[None, :] ** 2) / 41252.96)[pair].sum())
fLC = r["f_LC_obs"]; fsp = r["f_spec"]; Np = r["N_pos"]
out = dict(f_spec_target=f_spec_t, n_spec=int(len(x)), N_pos_nocap=Npos_all,
           N_exp_frozen=Np * fLC * fsp,
           N_exp_s1=Np * fLC * f_spec_t, N_exp_s2=Npos_all * fLC * fsp, N_exp_s3=Npos_all * fLC * f_spec_t,
           N_exp_s3_multi=Npos_all * r["stratified"]["multi_multi"]["f_LC_obs"] * f_spec_t,
           N_exp_s1_multi=Np * r["stratified"]["multi_multi"]["f_LC_obs"] * f_spec_t)
for k in list(out):
    if k.startswith("N_exp"): out[k.replace("N_exp", "p")] = float(1 - np.exp(-out[k]))
json.dump(out, open("results/t5_sensitivity.json", "w"), indent=1); print(json.dumps(out, indent=1))
