"""Refresh the N_exp fields in results/t5_null.json from the current positional trials (D7); the null itself is unchanged."""
import json, numpy as np
r = json.load(open("results/t5_null.json")); Np = json.load(open("results/t5_position.json"))["N_pos_expected"]
r["N_pos"] = Np
for lab, f in [("obs", r["f_LC_obs"]), ("obs_ub95", r["f_LC_obs_ub95"]), ("a", r["f_a"]), ("a_ub95", r["f_a_ub95"])]:
    ne = Np * f * r["f_spec"]; r[f"N_exp_{lab}"] = ne; r[f"p_global_{lab}"] = float(1 - np.exp(-ne))
mm = r["stratified"]["multi_multi"]; r["N_exp_multi"] = Np * mm["f_LC_obs"] * r["f_spec"]
json.dump(r, open("results/t5_null.json", "w"), indent=1); print(Np, r["N_exp_obs"], r["N_exp_a_ub95"])
