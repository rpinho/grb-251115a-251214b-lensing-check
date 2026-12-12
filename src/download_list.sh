#!/bin/bash
# download CTIME NaI files for control bursts (${CSV:-results/controls.csv}) into raw/fermi/ctime/
cd "$(dirname "$0")/.." ; mkdir -p raw/fermi/ctime
tail -n +2 ${CSV:-results/controls.csv} | while IFS=, read name t90 t90s fl dets rest; do
  yr=20${name:2:2}
  for d in ${dets//+/ }; do
    f=raw/fermi/ctime/glg_ctime_${d}_${name}_v00.pha
    [ -s "$f" ] && continue
    echo "https://heasarc.gsfc.nasa.gov/FTP/fermi/data/gbm/triggers/$yr/$name/current/glg_ctime_${d}_${name}_v00.pha $f"
  done
done | xargs -P 4 -n 2 sh -c 'curl -sS -f -o "$1" "$0" || echo "FAIL $0"'
ls raw/fermi/ctime | wc -l
