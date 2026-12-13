import sys, numpy as np; sys.path.insert(0,"src"); sys.path.insert(0,"_referee_audit")
import lc, indep as I
Ap=[f"raw/fermi/glg_ctime_{d}_bn251115139_v00.pha" for d in ["n8","n7","n6"]]
for ch in [4]:
    lc.CH=slice(ch,ch+1); L=lc.load(Ap); b=lc.background(L,-0.512,12.8); lc.CH=slice(1,5)
    t=L["t"]+lc.FINE/2
    for tt in [-50,-10,0,5,10,30,60]:
        i=np.argmin(abs(t-tt)); print("theirs bkg at",tt,b[i])
    # mine
    tot=0
    for p in Ap:
        t0,t1,c,e,_=I.native(p,ch); tm=(t0+t1)/2; te=12.288
        m=((tm>-60)&(tm<-5))|((tm>te+10)&(tm<te+80))
        coef=np.polyfit(tm[m],c[m]/e[m],2,w=e[m]/np.sqrt(np.maximum(c[m],1))); tot=tot+np.polyval(coef,np.array([-50,-10,0,5,10,30,60]))
        print(p[-30:], "native widths in fit:", np.unique(np.round(t1[m]-t0[m],3),return_counts=True))
    print("mine", tot)
    # raw data mean rates in windows (summed dets)
    m1=(t>-60)&(t<-5); m2=(t>22.3)&(t<92.3)
    E=np.where(L["E"]>0,L["E"],np.nan)
    print("data mean rate pre",np.nanmean((L["C"]/E)[m1&L["good"]]),"post",np.nanmean((L["C"]/E)[m2&L["good"]]))
    print("theirs model mean pre",b[m1].mean(),"post",b[m2].mean())
