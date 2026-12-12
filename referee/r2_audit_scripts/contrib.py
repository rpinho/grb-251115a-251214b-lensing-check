import numpy as np, sys
from astropy.table import Table
t = Table.read(sys.argv[1], format="ascii.csv")
e = np.asarray(t["error_radius"], float); mjd = np.asarray(t["trigger_time"], float)
nm = np.asarray(t["trigger_name"]).astype(str); ra=np.asarray(t["ra"],float); de=np.asarray(t["dec"],float)
m = e < 0.999
ee, mm = e[m], mjd[m]
dt = np.abs(mm[None,:]-mm[:,None]); p = (dt>=1)&(dt<=1000); np.fill_diagonal(p, False)
# per-burst contribution: each unordered pair area pi(e1^2+e2^2) -> burst i gets pi e_i^2 * n_partners
npart = p.sum(1)
c = np.pi*ee**2*npart/41252.96
print("total", c.sum())
for lo,hi in [(0,0.1),(0.1,0.3),(0.3,0.5),(0.5,0.999)]:
    s=(ee>lo)&(ee<=hi); print(lo,hi,s.sum(), round(c[s].sum(),4))
o = np.argsort(-c)
rs = np.asarray(t["ra"]).astype(str)[m]; ds=np.asarray(t["dec"]).astype(str)[m]
for i in o[:60]:
    print(nm[m][i], ee[i], rs[i], ds[i], round(c[i],4))
