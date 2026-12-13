"""Re-run T2b null: (i) authors' functions on all bar pairs, (ii) independent pipeline (indep.py) on the 48 obs pairs,
with Neyman-weighted (MODELW=0) and model-weighted (MODELW=1) backgrounds. Writes only to _referee_audit/."""
import sys, csv, json, collections, numpy as np
sys.path.insert(0,"src"); sys.path.insert(0,"_referee_audit")
import lc, t2b_bands as TB, t5_null as N, indep as I
from scipy import stats
tgt=json.load(open("results/t2_target.json"))
rows=list(csv.DictReader(open("results/controls.csv"))); bursts=[]; brow=[]
for row in rows:
    try: x=N.prep_burst(row)
    except Exception: continue
    if x is None or not np.isfinite(x["net"]) or x["net"]<=0: continue
    bursts.append(x); brow.append(row)
print("controls",len(bursts),flush=True)
fb=np.load("results/t5_null_arrays.npz")["fb"]
bar=(fb[:,0]>=0.01)&(fb[:,2]>=0.01); obs=(fb[:,0]>=tgt["p256"])&(fb[:,1]>=tgt["r256"])
print("bar",bar.sum(),"obs",obs.sum(),"obs subset of bar",np.all(bar[obs]),flush=True)
def verdict(ps):
    f=stats.combine_pvalues(np.clip(ps,1e-300,1),method="fisher")[1]
    return f,("FAIL" if min(ps)<0.001 or f<0.001 else "PASS" if min(ps)>=0.01 and f>=0.01 else "MARGINAL")
# (ii) independent on obs pairs first (fast)
indep_out=[]
for r in np.where(obs)[0]:
    i,j=int(fb[r,7]),int(fb[r,8]); X,Y=(i,j) if bursts[i]["net"]>=bursts[j]["net"] else (j,i)
    bx,by=bursts[X],bursts[Y]
    o=lc.compare_fast(bx,by,bx["win"],bx["t90"]/2); tau=float(o["tau"])
    t=bx["t"]; i0=int(round((bx["win"][0]-t[0])/lc.FINE)); i1=int(round((bx["win"][1]-t[0])/lc.FINE)); nb=(i1-i0)//4
    eA=t[i0]+0.256*np.arange(nb+1); eB=eA-tau
    px=[N.path(bx["name"],d) for d in bx["dets"]]; py=[N.path(by["name"],d) for d in by["dets"]]
    res={}
    for mw in (False,True):
        I.MODELW=mw; ps=[]; ks=[]
        for ch in [1,2,3,4]:
            a,va,_=I.series(px,ch,float(brow[X]["t90_start"]),float(brow[X]["t90"]),eA)
            b,vb,_=I.series(py,ch,float(brow[Y]["t90_start"]),float(brow[Y]["t90"]),eB)
            k,c=I.kfit(a,va,b,vb); ps.append(stats.chi2.sf(c,nb-2)); ks.append(k)
        f,v=verdict(ps); res["modelw" if mw else "neyman"]=dict(verdict=v,fisher=f,minp=min(ps),k=ks)
    indep_out.append(dict(row=int(r),X=bx["name"],Y=by["name"],tau=tau,netY_over_X=by["net"]/bx["net"],**res))
    print(r,bx["name"],by["name"],res["neyman"]["verdict"],res["modelw"]["verdict"],flush=True)
json.dump(indep_out,open("_referee_audit/indep_obs48.json","w"),indent=1)
for key in ("neyman","modelw"): print("INDEP obs48",key,collections.Counter(o[key]["verdict"] for o in indep_out),flush=True)
# (i) authors' functions, all bar pairs
need=sorted(set(fb[bar,7].astype(int))|set(fb[bar,8].astype(int))); cache={}
for i in need:
    x,row=bursts[i],brow[i]; paths=[N.path(x["name"],d) for d in x["dets"]]
    cache[i]={n:TB.band_series(paths,float(row["t90_start"]),float(row["t90"]),c) for n,c in TB.BANDS.items()}
out=[]
for r in np.where(bar)[0]:
    i,j=int(fb[r,7]),int(fb[r,8]); X,Y=(i,j) if bursts[i]["net"]>=bursts[j]["net"] else (j,i)
    o=lc.compare_fast(bursts[X],bursts[Y],bursts[X]["win"],bursts[X]["t90"]/2)
    res,f,v=TB.bandtest(cache[X],cache[Y],bursts[X]["win"],float(o["tau"]))
    out.append(dict(row=int(r),obs=bool(obs[r]),verdict=v,fisher=f,minp=min(res[n]["p256"] for n in TB.BANDS)))
json.dump(out,open("_referee_audit/authors_null_rerun.json","w"))
print("RERUN bar",collections.Counter(o["verdict"] for o in out)); print("RERUN obs",collections.Counter(o["verdict"] for o in out if o["obs"]))
