"""Pick control bursts per FREEZE T5: T90 in [3,60] s, fluence >= 1e-6, excluding targets; up to 400, numpy seed 1212.
Writes results/controls.csv with detectors (up to 3 NaI from bcat_detector_mask)."""
import numpy as np
from astropy.table import Table
t = Table.read("raw/fermi/fermigbrst.csv")
def nai(mask):
    s = str(mask).zfill(14)
    return [f"n{'0123456789ab'[i]}" for i in range(12) if s[i] == "1"]
ok = (t["t90"] >= 3) & (t["t90"] <= 60) & (t["fluence"] >= 1e-6) & ~np.isin(t["trigger_name"], ["bn251115139", "bn251214377"])
c = t[ok]
rng = np.random.default_rng(1212)
idx = rng.choice(len(c), size=min(400, len(c)), replace=False)
c = c[np.sort(idx)]
rows = []
with open("results/controls.csv", "w") as f:
    f.write("trigger_name,t90,t90_start,fluence,dets,flnc_comp_epeak,flnc_comp_epeak_pos_err,flnc_comp_epeak_neg_err,flnc_comp_index,flnc_comp_index_pos_err,flnc_comp_index_neg_err\n")
    for r in c:
        d = nai(r["bcat_detector_mask"])  # all mask NaIs; 3 brightest picked in analysis
        if not d: continue
        f.write(",".join(str(x) for x in [r["trigger_name"], r["t90"], r["t90_start"], r["fluence"], "+".join(d),
                 r["flnc_comp_epeak"], r["flnc_comp_epeak_pos_err"], r["flnc_comp_epeak_neg_err"],
                 r["flnc_comp_index"], r["flnc_comp_index_pos_err"], r["flnc_comp_index_neg_err"]]) + "\n")
print(ok.sum(), "eligible;", len(c), "selected")
print("target masks:", nai(t[t['trigger_name']=='bn251115139']['bcat_detector_mask'][0]), nai(t[t['trigger_name']=='bn251214377']['bcat_detector_mask'][0]))
