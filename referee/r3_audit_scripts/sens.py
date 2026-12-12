import json, numpy as np
from scipy.stats import norm, beta
s = json.load(open("results/t5_sensitivity.json"))
Np, Nn = 0.841405, 2.968937; fLC = 48/20000; fsp = json.load(open("results/t5_null.json"))["f_spec"]; fst = s["f_spec_target"]
for lab, c in [("pkg corr (denominator catalogue f_spec)", 0.19512195/fsp), ("corr with P(spec) in null pairs", 0.19512195/0.08939309)]:
    print(lab, round(c, 4))
    rows = [Np*fLC*fsp, Nn*fLC*fsp, Nn*fLC*fst, Nn*fLC*fst*c, 2*Nn*fLC*fst*c, 2*Nn*0.0035*fst*c,
            Np*8/16131, 2*Nn*8/16131, 2*Nn*beta.ppf(0.975, 9, 16131-8)]
    for ne, r in zip(rows, s["table"]):
        p = 1-np.exp(-ne); print(f"  {r['label']:<62} me {ne:.3e} ({norm.isf(p):.2f}σ)  pkg {r['N_exp']:.3e} ({r['z_one_sided']:.2f}σ)")
print("f_spec_target", fst, "= 43/369?", 43/369)
