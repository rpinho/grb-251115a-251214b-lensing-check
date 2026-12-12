"""T3: catalogue (scat) Comptonized fluence fits, per FREEZE + D1."""
import json, numpy as np
from astropy.io import fits
out = {}
for b in ["bn251115139", "bn251214377"]:
    h = fits.open(f"raw/fermi/glg_scat_all_{b}_flnc_comp_v00.fit")
    d = h["FIT PARAMS"].data
    ep, en_, epp = d["PARAM1"][0]; a, an, ap = d["PARAM2"][0]
    out[b] = dict(interval=[float(x) for x in d["TIMEBIN"][0]], epeak=float(ep), epeak_neg=float(en_), epeak_pos=float(epp),
                  alpha=float(a), alpha_neg=float(an), alpha_pos=float(ap), energy_fluence=float(d["NRGFLNC"][0][0]),
                  dets=[str(x) for x in h["DETECTOR DATA"].data["DETNAM"]])
A, B = out["bn251115139"], out["bn251214377"]
def lsig(x): return (np.log10(x["epeak"] + x["epeak_pos"]) - np.log10(x["epeak"] - x["epeak_neg"])) / 2
zE = abs(np.log10(A["epeak"]) - np.log10(B["epeak"])) / np.hypot(lsig(A), lsig(B))
zA = abs(A["alpha"] - B["alpha"]) / np.hypot((A["alpha_pos"] + A["alpha_neg"]) / 2, (B["alpha_pos"] + B["alpha_neg"]) / 2)
out.update(z_logEpeak=float(zE), z_alpha=float(zA),
           T3="PASS" if (zE <= 2 and zA <= 2) else ("FAIL" if (zE > 3 or zA > 3) else "MARGINAL"),
           fluence_ratio_scat=A["energy_fluence"] / B["energy_fluence"],
           note="Fit intervals differ (251214B catalogue interval covers only -1.0..5.1 s). GCN 43120 preliminary 251214B Epeak 1280+-80 keV (-0.6..9.9 s); GCN 42792 251115A Band Epeak 36+-6 keV.")
json.dump(out, open("results/t3_spectrum.json", "w"), indent=1); print(json.dumps(out, indent=1))
