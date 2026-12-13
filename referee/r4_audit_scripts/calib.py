"""Variance calibration of the lc.py per-band pipeline on burst-free data: mean of (x-mean)^2/var per 256 ms bin,
for grid phases 0..3 (64 ms steps) relative to the trigger-anchored grid; pre-trigger (256 ms native) vs post (64 ms native)."""
import sys, numpy as np; sys.path.insert(0,"src"); import lc
sets={"A":([f"raw/fermi/glg_ctime_{d}_bn251115139_v00.pha" for d in ["n6","n7","n8"]],-0.512,12.8),
      "B":([f"raw/fermi/glg_ctime_{d}_bn251214377_v00.pha" for d in ["n3","n4"]],-0.512,15.36)}
for nm,(paths,t90s,t90) in sets.items():
    for ch in [1,2,3,4]:
        lc.CH=slice(ch,ch+1); L=lc.load(paths); b=lc.background(L,t90s,t90); r,v=lc.net_series(L,b); lc.CH=slice(1,5)
        t=L["t"]; out=[]
        for lo,hi in [(-60,-5),(t90s+t90+10,t90s+t90+80)]:
            row=[]
            for ph in range(4):
                i0=int(round((lo-t[0])/lc.FINE))+ph; n=int((hi-lo)/lc.FINE)//4*4-4
                x=lc.rebin(r[i0:i0+n],4); vv=lc.rebin(v[i0:i0+n],4)/4
                row.append(np.mean((x-x.mean())**2/vv))
            out.append(row)
        print(nm,"ch",ch,"pre phases",np.round(out[0],2),"post",np.round(out[1],2), "mean net pre/post (bias)", )
