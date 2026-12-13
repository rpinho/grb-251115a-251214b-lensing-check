import sys, json; sys.path.insert(0,"src")
import t2b_bands as TB, t2_target as T
A_dets = T.pick3("bn251115139", ["n6","n7","n8"], -0.512, 12.8, (-0.512-0.2*12.8, -0.512+1.2*12.8))
winA=(-0.512-0.2*12.8, -0.512+1.2*12.8)
Ap=[f"raw/fermi/glg_ctime_{d}_bn251115139_v00.pha" for d in A_dets]
Bp=[f"raw/fermi/glg_ctime_{d}_bn251214377_v00.pha" for d in ["n3","n4"]]
Ab={n:TB.band_series(Ap,-0.512,12.8,c) for n,c in TB.BANDS.items()}
Bb={n:TB.band_series(Bp,-0.512,15.36,c) for n,c in TB.BANDS.items()}
print(TB.bandtest(Ab,Bb,winA,0.704))
