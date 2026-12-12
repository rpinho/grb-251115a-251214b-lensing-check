import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import sys; sys.path.insert(0, "src"); import lc
s = np.load("results/t2_series.npz"); k = float(s["k"]); tau = float(s["tau"])
t = s["t"]; A4 = lc.rebin(s["ar"], 4); B4 = lc.rebin(s["br"], 4); vA = lc.rebin(s["av"], 4) / 4; vB = lc.rebin(s["bv"], 4) / 4; t4 = lc.rebin(t, 4) + 0.128
fig, ax = plt.subplots(2, 1, figsize=(7, 5), sharex=True, gridspec_kw=dict(height_ratios=[3, 1]))
ax[0].step(t4, k * A4, where="mid", color="#1f77b4", label=f"GRB 251115A (GBM n6–n8) × {k:.3f}")
ax[0].errorbar(t4, B4, yerr=np.sqrt(vB), fmt="o", ms=3, color="#d62728", label=f"GRB 251214B (GBM n3–n4), shifted {tau:+.3f} s")
ax[0].set_ylabel("net rate, 12–300 keV (cts/s)"); ax[0].legend(fontsize=8)
z = (B4 - k * A4) / np.sqrt(vB + k * k * vA)
ax[1].axhline(0, color="k", lw=0.5); ax[1].plot(t4, z, "k.", ms=4); ax[1].set_ylabel("resid (σ)"); ax[1].set_xlabel("time since 251115A trigger (s), 256 ms bins")
r = json.load(open("results/t2_target.json"))
ax[0].set_title(f"GBM vs GBM: χ²/dof = {r['chi256']:.1f}/{r['dof256']:.0f} (p = {r['p256']:.2f}), r = {r['r256']:.2f}", fontsize=9)
plt.tight_layout(); plt.savefig("figures/t2_lightcurves.png", dpi=150); print("ok")
