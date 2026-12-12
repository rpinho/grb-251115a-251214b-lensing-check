import csv, numpy as np
rows = list(csv.DictReader(open("results/controls.csv"))); sp = []
for r in rows:
    try: v = [float(r[k]) for k in ("flnc_comp_epeak","flnc_comp_epeak_pos_err","flnc_comp_epeak_neg_err","flnc_comp_index","flnc_comp_index_pos_err","flnc_comp_index_neg_err")]
    except ValueError: continue
    e, ep, en, a, ap, an = v
    if np.all(np.isfinite(v)) and e > 0 and e > en: sp.append((np.log10(e), 0.5*np.log10((e+ep)/(e-en)), a, 0.5*(ap+an)))
sp = np.array(sp); n = len(sp); ok = 0; tot = 0
for i in range(n):
    for j in range(i+1, n):
        tot += 1; ok += abs(sp[i,0]-sp[j,0]) <= 2*np.hypot(sp[i,1], sp[j,1]) and abs(sp[i,2]-sp[j,2]) <= 2*np.hypot(sp[i,3], sp[j,3])
print(len(rows), n, tot, ok/tot)
