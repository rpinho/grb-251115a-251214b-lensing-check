import sys, json
from astropy.io import fits
ls = json.load(open(sys.argv[1]))
for p in sys.argv[2:]:
    h = fits.getheader(p, 0); n = p.split("_")[-2]
    print(n, repr(h.get("LOC_SRC")), "ERR=", h.get("ERR_RAD"), "RA/DEC", h.get("RA_OBJ"), h.get("DEC_OBJ"), "| json:", ls[n], "MATCH" if ls[n] == h.get("LOC_SRC") else "DIFF")
