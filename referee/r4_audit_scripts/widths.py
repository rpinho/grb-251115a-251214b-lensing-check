import sys,numpy as np; sys.path.insert(0,"_referee_audit"); import indep as I
for p in ["raw/fermi/glg_ctime_n6_bn251115139_v00.pha","raw/fermi/glg_ctime_n3_bn251214377_v00.pha"]:
    t0,t1,c,e,_=I.native(p,1); w=np.round(t1-t0,3)
    ch=np.where(np.diff(w)!=0)[0]
    print(p, "range",t0[0],t1[-1], "width changes at", [(round(t0[i+1],3),w[i],w[i+1]) for i in ch][:6])
