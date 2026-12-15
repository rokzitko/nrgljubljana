#!/bin/sh
# Run the z sweep of an example: ./run.sh 01_siam_lambda4 [bindir]
# For i = 1..16 the impurity model (imp_i/) and the band-only reference (ref_i/, model=CLEAN) are computed at z = i/16.
set -eu
case=${1:?usage: run.sh CASE [BINDIR]}
bindir=${2:-}
NRG=${bindir:+$bindir/}nrg
INIT=${bindir:+$bindir/}nrginit++
cd "$(dirname "$0")/$case"
for i in $(seq 1 16); do
  z=$(awk "BEGIN { print $i/16 }")
  for kind in imp ref; do
    d=${kind}_$i
    mkdir -p "$d"
    sed "s/^z=.*/z=$z/" param > "$d/param"
    [ $kind = ref ] && sed -i.bak "s/^model=.*/model=CLEAN/" "$d/param" && rm "$d/param.bak"
    (cd "$d" && "$INIT" > init.log 2>&1 && "$NRG" > nrg.log 2>&1) &
  done
  wait
done
echo "$case: 16 z values done"
