"""N2: read LOC_SRC from glg_tcat headers for every fermigbrst burst at the 1.000 deg radius floor."""
import re, json, urllib.request, numpy as np
from astropy.table import Table
from astropy.io import fits
t = Table.read("raw/fermi/fermigbrst.csv"); e = np.asarray(t["error_radius"], float)
names = [str(n) for n in t["trigger_name"][(e >= 0.999) & (e <= 1.001)]]
out = {}
for n in names:
    base = f"https://heasarc.gsfc.nasa.gov/FTP/fermi/data/gbm/triggers/20{n[2:4]}/{n}/current/"
    try:
        lst = urllib.request.urlopen(base, timeout=60).read().decode()
        f = sorted(set(re.findall(rf"glg_tcat_all_{n}_v\d+\.fit", lst)))[-1]
        p = f"raw/fermi/tcat/{f}"
        urllib.request.urlretrieve(base + f, p)
        out[n] = fits.getheader(p, 0).get("LOC_SRC", "?")
    except Exception as ex:
        out[n] = f"ERR {ex}"
json.dump(out, open("results/locsrc_floor.json", "w"), indent=1)
from collections import Counter; print(Counter(out.values()))
