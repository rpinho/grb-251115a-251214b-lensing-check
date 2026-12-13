"""Independent T2b re-implementation (no src/ imports). Direct 256 ms binning from native CTIME bins."""
import numpy as np, sys
from astropy.io import fits
from scipy import stats, optimize
W=0.256
import os
MODELW=os.environ.get("MODELW","1")=="1"
def native(path, ch):
    with fits.open(path) as h:
        tt=h[0].header["TRIGTIME"]; d=h["SPECTRUM"].data; eb=h["EBOUNDS"].data
        return d["TIME"]-tt, d["ENDTIME"]-tt, d["COUNTS"][:,ch].astype(float), d["EXPOSURE"].astype(float), (eb["E_MIN"][ch],eb["E_MAX"][ch])
def regrid(t0,t1,c,e,edges):
    C=np.zeros(len(edges)-1); E=np.zeros_like(C)
    for a,b,cc,ee in zip(t0,t1,c,e):
        if b<=edges[0] or a>=edges[-1] or b<=a: continue
        lo=np.clip(edges[:-1],a,b); hi=np.clip(edges[1:],a,b); f=(hi-lo)/(b-a)
        C+=cc*f; E+=ee*f
    return C,E
def series(paths, ch, t90s, t90, edges):
    Cs=0; Es=0; Bs=0
    for p in paths:
        t0,t1,c,e,eb=native(p,ch)
        tm=(t0+t1)/2; te=t90s+t90
        m=((tm>-60)&(tm<-5))|((tm>te+10)&(tm<te+80))
        r=c[m]/e[m]; coef=np.polyfit(tm[m],r,2,w=e[m]/np.sqrt(np.maximum(c[m],1)))
        if MODELW:
            for _ in range(5):  # weights from the model, not the data (removes Neyman bias)
                mod=np.polyval(coef,tm[m])*e[m]; coef=np.polyfit(tm[m],r,2,w=e[m]/np.sqrt(np.maximum(mod,1e-3)))
        C,E=regrid(t0,t1,c,e,edges)
        # background counts: integrate polynomial over bin times exposure fraction
        P=np.polyint(coef); bk=(np.polyval(P,edges[1:])-np.polyval(P,edges[:-1]))/W*E
        Cs=Cs+C; Es=Es+E; Bs=Bs+bk
    # summed-detector rate: per-det rates add; use counts/mean-exposure as in a sum of dets
    n=len(paths); Em=Es/n
    return (Cs-Bs)/Em, np.maximum(Cs,1)/Em**2, eb
def kfit(a,va,b,vb):
    f=lambda k: np.sum((b-k*a)**2/(vb+k*k*va))
    k0=max(np.sum(a*b)/np.sum(a*a),1e-4)
    r=optimize.minimize_scalar(f,bounds=(1e-4,10*k0+1),method="bounded"); return r.x, r.fun
if __name__=="__main__":
    tau=0.704; winA=(-0.512-0.2*12.8,-0.512+1.2*12.8)
    n=int(round((winA[1]-winA[0])/W)); eA=winA[0]+W*np.arange(n+1); eB=eA-tau
    Ap=[f"raw/fermi/glg_ctime_{d}_bn251115139_v00.pha" for d in ["n6","n7","n8"]]
    Bp=[f"raw/fermi/glg_ctime_{d}_bn251214377_v00.pha" for d in ["n3","n4"]]
    ps=[]; tot=0
    for ch in [1,2,3,4]:
        a,va,eb=series(Ap,ch,-0.512,12.8,eA); b,vb,_=series(Bp,ch,-0.512,15.36,eB)
        k,c=kfit(a,va,b,vb); p1=stats.chi2.sf(c,n-1); p2=stats.chi2.sf(c,n-2); ps.append(p2); tot+=c
        print(f"ch{ch} {eb[0]:.1f}-{eb[1]:.1f} keV n={n} chi2={c:.2f} k={k:.4f} p(n-2)={p2:.4f} p(n-1)={p1:.4f}")
    print("Fisher", stats.combine_pvalues(ps,method="fisher")[1], "sum chi2", tot)
