"""Download the full fermigbrst catalogue as VOTable -> results/fermigbrst.csv"""
import sys, urllib.request, urllib.parse
from astropy.io.votable import parse_single_table
q = "SELECT * FROM fermigbrst"
url = "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync?" + urllib.parse.urlencode(
    {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "votable", "QUERY": q, "MAXREC": 100000})
urllib.request.urlretrieve(url, "raw/fermi/fermigbrst.vot")
t = parse_single_table("raw/fermi/fermigbrst.vot").to_table()
t.write("raw/fermi/fermigbrst.csv", format="ascii.csv", overwrite=True)
print(len(t), t.colnames)
