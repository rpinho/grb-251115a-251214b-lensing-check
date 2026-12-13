import sys, numpy as np; sys.path.insert(0,"src"); sys.path.insert(0,"_referee_audit")
import t2b_bands as TB, lc, indep as I
tau=0.704; winA=(-0.512-0.2*12.8,-0.512+1.2*12.8); W=0.256
n=70; eA=winA[0]+W*np.arange(n+1); eB=eA-tau
Ap=[f"raw/fermi/glg_ctime_{d}_bn251115139_v00.pha" for d in ["n8","n7","n6"]]
Bp=[f"raw/fermi/glg_ctime_{d}_bn251214377_v00.pha" for d in ["n3","n4"]]
for ch in [1,2,3,4]:
    a,va,_=I.series(Ap,ch,-0.512,12.8,eA); b,vb,_=I.series(Bp,ch,-0.512,15.36,eB)
    A=TB.band_series(Ap,-0.512,12.8,ch); B=TB.band_series(Bp,-0.512,15.36,ch)
    t=A["t"]; i0=int(round((winA[0]-t[0])/lc.FINE)); s=11
    a2=lc.rebin(A["rate"][i0:i0+280],4); b2=lc.rebin(B["rate"][i0-s:i0+280-s],4)
    va2=lc.rebin(A["var"][i0:i0+280],4)/4; vb2=lc.rebin(B["var"][i0-s:i0+280-s],4)/4
    print(ch,"A sum",a.sum()*W,a2.sum()*W,"B sum",b.sum()*W,b2.sum()*W,"var ratio A",np.median(va/va2),"B",np.median(vb/vb2))
    print("   max|da|",np.max(np.abs(a-a2)),"rms a",np.std(a), " max|db|",np.max(np.abs(b-b2)),"rms b",np.std(b))
    for nm,x in [("mine",(a,va,b,vb)),("theirs",(a2,va2,b2,vb2))]:
        print("   ",nm,"k,chi",I.kfit(*x))
