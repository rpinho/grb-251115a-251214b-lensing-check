"""D5/D6 sensitivity: frozen value plus the known biases (referee M3). Post-outcome; does not change the frozen verdict."""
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
f_spec_t = float(((np.abs(x[:, 0] - lA) / np.hypot(sA, sB) <= 2) & (np.abs(x[:, 1] - aA) / np.hypot(saA, saB) <= 2)).mean())
import os
t = Table.read("raw/fermi/fermigbrst.csv"); e = np.asarray(t["error_radius"], float)
_ls = json.load(open("results/locsrc_floor.json")) if os.path.exists("results/locsrc_floor.json") else {}
_floor_nongbm = np.array([("GBM" not in str(_ls.get(str(n), "GBM"))) for n in t["trigger_name"]])
m = np.isfinite(e) & ((e < 0.999) | ((e >= 0.999) & (e <= 1.001) & _floor_nongbm))   # D6+D7
e = e[m]; mjd = np.asarray(t["trigger_time"], float)[m]
dt = np.abs(mjd[None, :] - mjd[:, None]); pair = np.triu(dt >= 1, 1)
Npos_nocap = float((np.pi * (e[:, None] ** 2 + e[None, :] ** 2) / 41252.96)[pair].sum())
Np = json.load(open("results/t5_position.json"))["N_pos_expected"]; fLC = r["f_LC_obs"]; fLC_hi = 0.0035; fsp = r["f_spec"]
corr = r["lc_spec_correlation"]["spec_rate_given_LCobs_pass"] / fsp   # N1: P(spec | LC as good as observed) / P(spec)
rows = [
    ("frozen (D6-corrected sample, 1-1000 d)", Np, fLC, fsp, 1, 1),
    ("no 1000 d cap", Npos_nocap, fLC, fsp, 1, 1),
    ("no cap + spectral null at 251214B precision (s1)", Npos_nocap, fLC, f_spec_t, 1, 1),
    ("no cap + s1 + LC-spectrum correlation", Npos_nocap, fLC, f_spec_t, corr, 1),
    ("no cap + s1 + correlation + x2 Swift-only trials", Npos_nocap, fLC, f_spec_t, corr, 2),
    ("as above, referee's f_LC = 0.0035", Npos_nocap, fLC_hi, f_spec_t, corr, 2),
]
jr = r["lc_spec_correlation"]["joint_rate"]   # pairs passing LC-as-good-as-observed AND the T3 bar, measured jointly
rows += [("empirical joint LC+spectrum rate, frozen trials", Np, jr, 1, 1, 1),
         ("empirical joint rate, no cap, x2 Swift-only trials", Npos_nocap, jr, 1, 1, 2)]
from scipy.stats import beta as _beta
c_ = r["lc_spec_correlation"]; jr_ub = float(_beta.ppf(0.975, c_["joint_LCobs_and_spec"] + 1, c_["n_with_spec"] - c_["joint_LCobs_and_spec"]))
rows += [("empirical joint rate 95% upper, no cap, x2 Swift-only trials", Npos_nocap, jr_ub, 1, 1, 2)]
out = dict(f_spec_target=f_spec_t, N_pos=Np, N_pos_nocap=Npos_nocap, lc_spec_corr_factor=corr, table=[])
for lab, a, b, c, d, f in rows:
    ne = a * b * c * d * f
    out["table"].append(dict(label=lab, N_pos=a, f_LC=b, f_spec=c, corr=d, trials_factor=f, N_exp=ne, p=float(1 - np.exp(-ne))))
json.dump(out, open("results/t5_sensitivity.json", "w"), indent=1)
from scipy.stats import norm
for row in out["table"]: row["z_one_sided"] = float(norm.isf(row["p"]))
json.dump(out, open("results/t5_sensitivity.json", "w"), indent=1)
for row in out["table"]: print(f"{row['label']:<60} N_exp={row['N_exp']:.2e} p={row['p']:.2e}")
