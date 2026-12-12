#!/bin/bash
# retry failed CTIME downloads with v01/v02
cd "$(dirname "$0")/.."
grep FAIL results/download.log | awk '{print $2}' | while read u; do
  for v in v01 v02 v03; do
    u2=${u/_v00.pha/_$v.pha}; f=raw/fermi/ctime/$(basename $u2)
    curl -sS -f -o "$f" "$u2" 2>/dev/null && { echo "OK $u2"; break; }
  done
done
