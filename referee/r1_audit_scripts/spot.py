import sys, json, csv, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, sys.argv[1]); import myLC as M
sys.argv_saved = list(sys.argv); sys.argv = [sys.argv[0]] + ["x"] * 5
import importlib.util
spec = importlib.util.spec_from_file_location("mn", sys.argv_saved[1] + "/my_null.py")
src = open(sys.argv_saved[1] + "/my_null.py").read().split("rows = {r")[0]   # only defs
ns = {}; exec(compile(src, "my_null_defs", "exec"), ns); vcompare = ns["vcompare"]
sys.path.insert(0, sys.argv_saved[2]); import lc as BL    # bundle code, for cross-validation only
J = json.load(open("out/my_null.json")); rows = {r["trigger_name"]: r for r in csv.DictReader(open("../results/controls.csv"))}
files = J["files"]; pairs = J["pairs"]
P = np.array([(p[2], p[3]) for p in pairs]); passing = [p for p, q in zip(pairs, P) if q[0] >= 0.5549 and q[1] >= 0.8422]
rng = np.random.default_rng(99); failing = [pairs[i] for i in rng.choice(len(pairs), 40, replace=False) if not (P[i, 0] >= 0.5549 and P[i, 1] >= 0.8422)][:3]
sel = [passing[0], passing[1], passing[5]] + failing
fig, axs = plt.subplots(len(sel), 1, figsize=(7, 2.2 * len(sel)))
for ax, p in zip(axs, sel):
    a, b = p[0], p[1]
    ra, rb = rows[a], rows[b]
    X = M.net(files[a], float(ra["t90_start"]), float(ra["t90"])); Y = M.net(files[b], float(rb["t90_start"]), float(rb["t90"]))
    w = (float(ra["t90_start"]) - 0.2 * float(ra["t90"]), float(ra["t90_start"]) + 1.2 * float(ra["t90"]))
    o = vcompare(X, Y, w, float(ra["t90"]) / 2)
    # bundle code on same files
    def bl(fs, t90s, t90):
        L = BL.load(fs); bk = BL.background(L, t90s, t90); r, v = BL.net_series(L, bk); return dict(t=L["t"], rate=r, var=v, fine=L["fine"])
    oB = BL.compare_fast(bl(files[a], float(ra["t90_start"]), float(ra["t90"])), bl(files[b], float(rb["t90_start"]), float(rb["t90"])), w, float(ra["t90"]) / 2)
    print(f"{a}/{b}: T90 {ra['t90']}/{rb['t90']} | mine p256={o['p256']:.3f} r={o['r256']:.3f} p64={o['p64']:.3f} tau={o['tau']:+.2f} k={o['k']:.3f}"
          f" | bundle p256={oB['p256']:.3f} r={oB['r256']:.3f} p64={oB['p64']:.3f} tau={oB['tau']:+.2f} | Comp Ep {ra['flnc_comp_epeak']}/{rb['flnc_comp_epeak']} alpha {ra['flnc_comp_index']}/{rb['flnc_comp_index']}")
    i0 = int(np.argmin(abs(X["t"] - M.DT / 2 - w[0]))); n = int(round((w[1] - w[0]) / M.DT)) // 4 * 4; s = int(round(o["tau"] / M.DT))
    t4 = M.reb(X["t"][i0:i0 + n]); A4 = M.reb(X["rate"][i0:i0 + n]); B4 = M.reb(Y["rate"][i0 - s:i0 + n - s]); vB = M.reb(Y["var"][i0 - s:i0 + n - s]) / 4
    ax.step(t4, o["k"] * A4, where="mid", label=f"{a} x{o['k']:.2f}"); ax.errorbar(t4, B4, np.sqrt(vB), fmt=".", ms=2, color="r", label=f"{b} shifted {o['tau']:+.2f}s")
    ax.set_title(f"p256={o['p256']:.2f} r256={o['r256']:.2f}", fontsize=8); ax.legend(fontsize=6)
plt.tight_layout(); plt.savefig("out/spot_pairs.png", dpi=90)
