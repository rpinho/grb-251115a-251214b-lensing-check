"""T2b (FREEZE D8): per-band light-curve match, target pair and generic-pair null.
tau fixed at each pair's summed-T2 best fit; k free per band; chi2 p at 256 ms per band; Fisher combination."""
import sys, csv, json
import numpy as np
from scipy import stats
sys.path.insert(0, "src")
import lc
import t2_target as T
import t5_null as N

BANDS = {"ch1": 1, "ch2": 2, "ch3": 3, "ch4": 4}
SUM = slice(1, 5)


def shifted(B, s):
    """B'(i) = B(i - s): B' aligned so that compare at zero lag equals compare at tau = s*FINE."""
    out = dict(B)
    for key in ("rate", "var"):
        x = np.full_like(B[key], np.nan)
        if s >= 0: x[s:] = B[key][:len(x) - s]
        else: x[:s] = B[key][-s:]
        out[key] = x
    f = np.zeros_like(B["fine"])
    if s >= 0: f[s:] = B["fine"][:len(f) - s]
    else: f[:s] = B["fine"][-s:]
    out["fine"] = f
    return out


def fixed_tau(A, B, win, tau):
    return lc.compare_fast(A, shifted(B, int(round(tau / lc.FINE))), win, 0.0)


def band_series(paths, t90s, t90, ch):
    lc.CH = slice(ch, ch + 1)
    try:
        L = lc.load(paths); b = lc.background(L, t90s, t90); r, v = lc.net_series(L, b)
    finally:
        lc.CH = SUM
    return dict(t=L["t"], rate=r, var=v, fine=L["fine"], E=L["E"])


def bandtest(Abands, Bbands, win, tau):
    res = {}
    for name in BANDS:
        o = fixed_tau(Abands[name], Bbands[name], win, tau)
        res[name] = None if o is None else dict(p256=float(o["p256"]), chi256=float(o["chi256"]), dof=int(o["dof256"]), k=float(o["k"]))
    ps = [res[n]["p256"] for n in BANDS if res[n] is not None]
    if len(ps) < len(BANDS):
        return res, None, "NA"
    fisher = float(stats.combine_pvalues(np.clip(ps, 1e-300, 1), method="fisher")[1])
    if min(ps) < 0.001 or fisher < 0.001: verdict = "FAIL"
    elif min(ps) >= 0.01 and fisher >= 0.01: verdict = "PASS"
    else: verdict = "MARGINAL"
    return res, fisher, verdict


def main():
    # target
    A_dets = T.pick3("bn251115139", ["n6", "n7", "n8"], -0.512, 12.8, (-0.512 - 0.2 * 12.8, -0.512 + 1.2 * 12.8))
    winA = (-0.512 - 0.2 * 12.8, -0.512 + 1.2 * 12.8)
    tgt = json.load(open("results/t2_target.json"))
    Ap = [f"raw/fermi/glg_ctime_{d}_bn251115139_v00.pha" for d in A_dets]
    Bp = [f"raw/fermi/glg_ctime_{d}_bn251214377_v00.pha" for d in ["n3", "n4"]]
    Ab = {n: band_series(Ap, -0.512, 12.8, c) for n, c in BANDS.items()}
    Bb = {n: band_series(Bp, -0.512, 15.36, c) for n, c in BANDS.items()}
    tres, tf, tv = bandtest(Ab, Bb, winA, tgt["tau"])
    print("TARGET", tv, "fisher", tf); [print(" ", k, v) for k, v in tres.items()]

    # null: rebuild the T5(b) burst list exactly as t5_null.main does
    rows = list(csv.DictReader(open("results/controls.csv")))
    bursts, brow = [], []
    for row in rows:
        try:
            x = N.prep_burst(row)
        except Exception:
            continue
        if x is None or not np.isfinite(x["net"]) or x["net"] <= 0: continue
        bursts.append(x); brow.append(row)
    print("controls loaded:", len(bursts))
    fb = np.load("results/t5_null_arrays.npz")["fb"]
    bar = (fb[:, 0] >= 0.01) & (fb[:, 2] >= 0.01)
    obs = (fb[:, 0] >= tgt["p256"]) & (fb[:, 1] >= tgt["r256"])
    need = sorted(set(fb[bar, 7].astype(int)) | set(fb[bar, 8].astype(int)))
    cache = {}
    for i in need:
        x, row = bursts[i], brow[i]
        paths = [N.path(x["name"], d) for d in x["dets"]]
        try:
            cache[i] = {n: band_series(paths, float(row["t90_start"]), float(row["t90"]), c) for n, c in BANDS.items()}
        except Exception as e:
            print("band skip", x["name"], e)
    out = []
    for r in np.where(bar)[0]:
        i, j = int(fb[r, 7]), int(fb[r, 8])
        X, Y = (i, j) if bursts[i]["net"] >= bursts[j]["net"] else (j, i)
        if X not in cache or Y not in cache: continue
        o = lc.compare_fast(bursts[X], bursts[Y], bursts[X]["win"], bursts[X]["t90"] / 2)
        if o is None: continue
        res, f, v = bandtest(cache[X], cache[Y], bursts[X]["win"], float(o["tau"]))
        out.append(dict(row=int(r), obs=bool(obs[r]), verdict=v, fisher=f,
                        minp=min(res[n]["p256"] for n in BANDS) if v != "NA" else None))
    vb = np.array([o["verdict"] for o in out]); ob = np.array([o["obs"] for o in out])
    summ = dict(
        target=dict(verdict=tv, fisher=tf, bands=tres, tau=tgt["tau"], dets_A=A_dets, dets_B=["n3", "n4"]),
        null_bar=dict(n=int((vb != "NA").sum()), pass_=int((vb == "PASS").sum()), marginal=int((vb == "MARGINAL").sum()), fail=int((vb == "FAIL").sum())),
        null_obs=dict(n=int(((vb != "NA") & ob).sum()), pass_=int(((vb == "PASS") & ob).sum()), marginal=int(((vb == "MARGINAL") & ob).sum()), fail=int(((vb == "FAIL") & ob).sum())),
        n_bar_pairs=int(bar.sum()), n_obs_pairs=int(obs.sum()))
    json.dump(summ, open("results/t2b_bands.json", "w"), indent=1)
    json.dump(out, open("results/t2b_null_pairs.json", "w"))
    print(json.dumps({k: v for k, v in summ.items() if k != "target"}, indent=1))


if __name__ == "__main__":
    main()
