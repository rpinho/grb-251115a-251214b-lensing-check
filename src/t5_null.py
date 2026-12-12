"""T5 (a) target-specific dimmed null f_a, (b) generic pair null f_LC, (c) spectral null f_spec. FREEZE + D1-D3."""
import sys, glob, json, csv
import numpy as np
sys.path.insert(0, "src")
import lc
import t2_target as T

def path(name, d):
    f = sorted(glob.glob(f"raw/fermi/ctime/glg_ctime_{d}_{name}_v*.pha"))
    return f[-1] if f else None

def prep_burst(row):
    name, t90, t90s = row["trigger_name"], float(row["t90"]), float(row["t90_start"])
    dets = [d for d in row["dets"].split("+") if path(name, d)]
    if not dets: return None
    win = (t90s - 0.2 * t90, t90s + 1.2 * t90)
    per = []
    for d in dets:
        L = lc.load([path(name, d)]); b = lc.background(L, t90s, t90); r, v = lc.net_series(L, b)
        m = (L["t"] >= win[0]) & (L["t"] < win[1])
        per.append((np.nansum(r[m] * lc.FINE), d))
    use = [d for _, d in sorted(per, reverse=True)[:3]]
    L = lc.load([path(name, d) for d in use]); b = lc.background(L, t90s, t90); r, v = lc.net_series(L, b)
    m = (L["t"] >= win[0]) & (L["t"] < win[1])
    net = float(np.nansum(r[m] * L["E"][m]))
    return dict(name=name, t=L["t"], rate=r, var=v, fine=L["fine"], E=L["E"], bkg=b, win=win, t90=t90, net=net, dets=use,
                npk=npeaks(L["t"], r, v, (t90s, t90s + t90)))

def npeaks(t, r, v, w):
    """D4: peaks with prominence >= 3 sigma on the 256 ms net rate inside the T90 window."""
    from scipy.signal import find_peaks
    i0 = int(np.searchsorted(t, w[0])); i1 = int(np.searchsorted(t, w[1]))
    n = (i1 - i0) // 4 * 4
    if n < 8: return 1
    rr = lc.rebin(np.nan_to_num(r[i0:i0 + n]), 4); ss = np.sqrt(lc.rebin(np.nan_to_num(v[i0:i0 + n]), 4) / 4)
    rr = np.concatenate([[0], rr, [0]]); ss = np.concatenate([[ss.mean()], ss, [ss.mean()]])
    pk, pr = find_peaks(rr, prominence=0)
    return int(np.sum(pr["prominences"] >= 3 * ss[pk]))

def main():
    rows = list(csv.DictReader(open("results/controls.csv")))
    tgt = json.load(open("results/t2_target.json"))
    A = T.prep("bn251115139", ["n6", "n7", "n8"], -0.512, 12.8)
    B = T.prep("bn251214377", ["n3", "n4"], -0.512, 15.36)
    winA = (-0.512 - 0.2 * 12.8, -0.512 + 1.2 * 12.8)
    obs = lc.compare_fast(A, B, winA, 12.8 / 2)
    p_obs, r_obs = float(obs["p256"]), float(obs["r256"])
    Bnet = tgt["B_netcounts"]
    bursts = []
    for row in rows:
        try:
            x = prep_burst(row)
        except Exception as e:
            print("skip", row["trigger_name"], e); continue
        if x is None or not np.isfinite(x["net"]) or x["net"] <= 0: continue
        bursts.append(x)
    print("controls loaded:", len(bursts))
    rng = np.random.default_rng(1212)
    # (a) dimmed to B's SNR on B's background, compared with A
    fa = []
    for x in bursts:
        f = min(1.0, Bnet / x["net"])
        # X source rate on the common 64 ms grid (trigger-anchored), placed on B's exposure and background
        src = np.clip(np.nan_to_num(x["rate"]) * f, 0, None)
        for rep in range(3):
            mu = (src + B["bkg"]) * B["E"]
            C = rng.poisson(np.clip(mu, 0, None)).astype(float)
            E = np.where(B["E"] > 0, B["E"], np.nan)
            Xd = dict(t=B["t"], rate=C / E - B["bkg"], var=np.maximum(C, 1) / E ** 2, fine=B["fine"] & x["fine"])
            o = lc.compare_fast(A, Xd, winA, 12.8 / 2)
            if o is None: continue
            fa.append((x["name"], rep, f, float(o["p256"]), float(o["r256"]), float(o["p64"])))
    fa = np.array([(r[2], r[3], r[4], r[5]) for r in fa]); names_a = None
    pass_a = (fa[:, 1] >= p_obs) & (fa[:, 2] >= r_obs)
    pass_a_bar = (fa[:, 1] >= 0.01) & (fa[:, 3] >= 0.01)
    # (b) generic pairs at native SNR, brighter = template
    nb = len(bursts); npairs = min(20000, nb * (nb - 1) // 2)
    allp = [(i, j) for i in range(nb) for j in range(i + 1, nb)]
    sel = rng.choice(len(allp), size=npairs, replace=False)
    fb = []
    for s in sel:
        i, j = allp[s]
        X, Y = (bursts[i], bursts[j]) if bursts[i]["net"] >= bursts[j]["net"] else (bursts[j], bursts[i])
        o = lc.compare_fast(X, Y, X["win"], X["t90"] / 2)
        if o is None: continue
        fb.append((float(o["p256"]), float(o["r256"]), float(o["p64"]), Y["net"] / X["net"],
                   X["npk"], Y["npk"], max(X["t90"], Y["t90"]) / min(X["t90"], Y["t90"]), i, j))
    fb = np.array(fb)
    b_pass_bar = (fb[:, 0] >= 0.01) & (fb[:, 2] >= 0.01)
    b_pass_obs = (fb[:, 0] >= p_obs) & (fb[:, 1] >= r_obs)
    # (c) spectral null from catalogue Comp fits (browse table), same bars as T3
    sp = []
    for r_ in rows:
        try:
            e, ep, en, a, ap, an = (float(r_[k]) for k in ["flnc_comp_epeak", "flnc_comp_epeak_pos_err", "flnc_comp_epeak_neg_err", "flnc_comp_index", "flnc_comp_index_pos_err", "flnc_comp_index_neg_err"])
        except ValueError:
            continue
        if not all(np.isfinite([e, ep, en, a, ap, an])) or e <= 0 or e - en <= 0: continue
        sp.append((np.log10(e), (np.log10(e + ep) - np.log10(e - en)) / 2, a, (ap + an) / 2))
    sp = np.array(sp); ns = len(sp)
    I, J = np.triu_indices(ns, 1)
    zE = np.abs(sp[I, 0] - sp[J, 0]) / np.hypot(sp[I, 1], sp[J, 1]); zA = np.abs(sp[I, 2] - sp[J, 2]) / np.hypot(sp[I, 3], sp[J, 3])
    f_spec = float(np.mean((zE <= 2) & (zA <= 2)))
    # LC-spectrum correlation inside the light-curve null pairs (referee M3c)
    spec_by = {}
    for r_ in rows:
        try:
            e, ep, en, a, ap, an = (float(r_[k]) for k in ["flnc_comp_epeak", "flnc_comp_epeak_pos_err", "flnc_comp_epeak_neg_err", "flnc_comp_index", "flnc_comp_index_pos_err", "flnc_comp_index_neg_err"])
            if all(np.isfinite([e, ep, en, a, ap, an])) and e > 0 and e - en > 0:
                spec_by[r_["trigger_name"]] = (np.log10(e), (np.log10(e + ep) - np.log10(e - en)) / 2, a, (ap + an) / 2)
        except ValueError:
            pass
    sp_pass = np.full(len(fb), np.nan)
    for q, row_ in enumerate(fb):
        n1, n2 = bursts[int(row_[7])]["name"], bursts[int(row_[8])]["name"]
        if n1 in spec_by and n2 in spec_by:
            u, v = spec_by[n1], spec_by[n2]
            sp_pass[q] = float(abs(u[0] - v[0]) / np.hypot(u[1], v[1]) <= 2 and abs(u[2] - v[2]) / np.hypot(u[3], v[3]) <= 2)
    hs = np.isfinite(sp_pass)
    corr = dict(n_with_spec=int(hs.sum()),
                spec_rate_given_LCbar_pass=float(np.nanmean(sp_pass[hs & b_pass_bar])), spec_rate_given_LCbar_fail=float(np.nanmean(sp_pass[hs & ~b_pass_bar])),
                n_LCobs_pass_with_spec=int((hs & b_pass_obs).sum()), spec_rate_given_LCobs_pass=float(np.nanmean(sp_pass[hs & b_pass_obs])) if (hs & b_pass_obs).any() else None,
                joint_LCobs_and_spec=int(np.nansum(sp_pass[hs & b_pass_obs])), joint_rate=float(np.nansum(sp_pass[hs & b_pass_obs]) / hs.sum()))
    corr["ratio_pass_fail"] = corr["spec_rate_given_LCbar_pass"] / corr["spec_rate_given_LCbar_fail"]
    # D4 (e) stratified
    tA = dict(t=A["t"]); npkA = npeaks(A["t"], A["rate"], A["var"], (-0.512, -0.512 + 12.8))
    npkB = npeaks(B["t"], B["rate"], B["var"], (-0.512, -0.512 + 15.36))
    strat = {}
    for lab, cond in [("multi_multi", (fb[:, 4] >= 2) & (fb[:, 5] >= 2)), ("single_single", (fb[:, 4] == 1) & (fb[:, 5] == 1))]:
        m = cond & (fb[:, 6] <= 2)
        strat[lab] = dict(n=int(m.sum()), pass_obs=int(b_pass_obs[m].sum()), f_LC_obs=float(b_pass_obs[m].mean()) if m.any() else None,
                          pass_bar=int(b_pass_bar[m].sum()), f_LC_pass=float(b_pass_bar[m].mean()) if m.any() else None)
    peak_hist = np.bincount([x["npk"] for x in bursts]).tolist()
    # D4 (f) positional-overlap pairs
    ov = {r_["trigger_name"]: r_ for r_ in csv.DictReader(open("results/overlap_bursts.csv"))}
    names = list(ov)
    ovres = []
    for i in range(0, len(names), 2):
        X, Y = prep_burst(ov[names[i]]), prep_burst(ov[names[i + 1]])
        if X is None or Y is None: ovres.append((names[i], names[i + 1], "missing data")); continue
        if X["net"] < Y["net"]: X, Y = Y, X
        o = lc.compare_fast(X, Y, X["win"], X["t90"] / 2)
        def z(a, b):
            try:
                e1, p1, n1, a1, ap1, an1 = (float(ov[a][k]) for k in ["flnc_comp_epeak", "flnc_comp_epeak_pos_err", "flnc_comp_epeak_neg_err", "flnc_comp_index", "flnc_comp_index_pos_err", "flnc_comp_index_neg_err"])
                e2, p2, n2, a2, ap2, an2 = (float(ov[b][k]) for k in ["flnc_comp_epeak", "flnc_comp_epeak_pos_err", "flnc_comp_epeak_neg_err", "flnc_comp_index", "flnc_comp_index_pos_err", "flnc_comp_index_neg_err"])
                s1 = (np.log10(e1 + p1) - np.log10(e1 - n1)) / 2; s2 = (np.log10(e2 + p2) - np.log10(e2 - n2)) / 2
                return float(abs(np.log10(e1) - np.log10(e2)) / np.hypot(s1, s2)), float(abs(a1 - a2) / np.hypot((ap1 + an1) / 2, (ap2 + an2) / 2))
            except (ValueError, ZeroDivisionError):
                return None, None
        zE, zA = z(X["name"], Y["name"])
        ovres.append(dict(template=X["name"], other=Y["name"], p256=float(o["p256"]), r256=float(o["r256"]), p64=float(o["p64"]),
                          npk=(X["npk"], Y["npk"]), T2=("PASS" if o["p256"] >= 0.01 and o["p64"] >= 0.01 else ("FAIL" if min(o["p256"], o["p64"]) < 0.001 else "MARGINAL")),
                          z_logEp=zE, z_alpha=zA))
    pos = json.load(open("results/t5_position.json"))
    Npos = pos["N_pos_expected"]
    def ub(k, n):  # 95% upper bound for zero/low counts (Clopper-Pearson-ish via beta)
        from scipy.stats import beta
        return float(beta.ppf(0.95, k + 1, n - k)) if n > 0 else np.nan
    res = dict(p256_obs=p_obs, r256_obs=r_obs, p64_obs=float(obs["p64"]), n_controls=nb,
               a_n=int(len(fa)), a_pass_obs=int(pass_a.sum()), f_a=float(pass_a.mean()), f_a_ub95=ub(int(pass_a.sum()), len(fa)),
               a_pass_bar=int(pass_a_bar.sum()), f_a_bar=float(pass_a_bar.mean()),
               b_n=int(len(fb)), b_pass_bar=int(b_pass_bar.sum()), f_LC_pass=float(b_pass_bar.mean()),
               b_pass_obs=int(b_pass_obs.sum()), f_LC_obs=float(b_pass_obs.mean()), f_LC_obs_ub95=ub(int(b_pass_obs.sum()), len(fb)),
               spec_n_bursts=ns, spec_n_pairs=int(len(I)), f_spec=f_spec, N_pos=Npos,
               npeaks_target_A=npkA, npeaks_target_B=npkB, peak_class_hist=peak_hist, stratified=strat, overlap_pairs=ovres, lc_spec_correlation=corr,
               overlap_pairs_note='Pairs at the 1.000 deg floor: bn241223506/bn251118855 is in the D7 sample (LAT position); the other four involve GBM-only positions and are illustration only')
    mm = strat["multi_multi"]
    if mm["n"]:
        k_, n_ = mm["pass_obs"], mm["n"]
        res["N_exp_multi"] = Npos * (k_ / n_) * f_spec; res["N_exp_multi_ub95"] = Npos * ub(k_, n_) * f_spec
        res["p_global_multi_ub95"] = float(1 - np.exp(-res["N_exp_multi_ub95"]))
    for lab, f in [("obs", res["f_LC_obs"]), ("obs_ub95", res["f_LC_obs_ub95"]), ("a", res["f_a"]), ("a_ub95", res["f_a_ub95"])]:
        ne = Npos * f * f_spec; res[f"N_exp_{lab}"] = ne; res[f"p_global_{lab}"] = float(1 - np.exp(-ne))
    json.dump(res, open("results/t5_null.json", "w"), indent=1)
    np.savez("results/t5_null_arrays.npz", fa=fa, fb=fb)
    print(json.dumps(res, indent=1))

if __name__ == "__main__":
    main()
