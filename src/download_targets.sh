#!/bin/bash
# target GBM CTIME/TTE and catalogue spectral fit files into raw/fermi/
cd "$(dirname "$0")/.."; mkdir -p raw/fermi; cd raw/fermi
U=https://heasarc.gsfc.nasa.gov/FTP/fermi/data/gbm/triggers/2025
for d in n6 n7 n8; do curl -sSO $U/bn251115139/current/glg_ctime_${d}_bn251115139_v00.pha; done
for d in n3 n4 n5; do curl -sSO $U/bn251214377/current/glg_ctime_${d}_bn251214377_v00.pha; done
for b in bn251115139 bn251214377; do for m in comp band; do curl -sSO $U/$b/current/glg_scat_all_${b}_flnc_${m}_v00.fit; done; done
