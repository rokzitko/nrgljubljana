#!/bin/sh
# Run one example: ./run.sh 01_keepenergy_sweep [bindir]
# CASE is a directory next to this script or a path (as used by the examples of the other diagnostics).
# Each line of CASE/runs is a run name followed by parameter overrides (key=value). The run is made in CASE/<name>/
# from CASE/param with these parameters replaced. If CASE/ref.param exists (a band-only reference for impurity
# thermodynamics), it is run in CASE/<name>/ref/ with the overrides of the keys it contains (the same truncation).
# bindir defaults to the tools on PATH.
set -eu
case=${1:?usage: run.sh CASE [BINDIR]}
bindir=${2:-}
NRG=${bindir:+$bindir/}nrg
INIT=${bindir:+$bindir/}nrginit++

# prepare DIR/param from SRC with the overrides; with strict=1 every key must be present in SRC
prepare() {
  dir=$1 src=$2 strict=$3; shift 3
  mkdir -p "$dir"
  cp "$src" "$dir/param"
  for kv in "$@"; do
    key=${kv%%=*}
    if grep -q "^$key=" "$dir/param"; then
      sed -i.bak "s/^$key=.*/$kv/" "$dir/param" && rm "$dir/param.bak"
    elif [ "$strict" = 1 ]; then
      echo "$case: no line $key= in $src" >&2; exit 1
    fi
  done
}

if [ -d "$case" ]; then cd "$case"; else cd "$(dirname "$0")/$case"; fi
while read -r name overrides; do
  [ -n "$name" ] || continue
  start=$(date +%s)
  prepare "$name" param 1 $overrides
  (cd "$name" && "$INIT" > init.log 2>&1 && "$NRG" > nrg.log 2>&1)
  if [ -f ref.param ]; then
    prepare "$name/ref" ref.param 0 $overrides
    (cd "$name/ref" && "$INIT" > init.log 2>&1 && "$NRG" > nrg.log 2>&1)
  fi
  summary=$(grep -E '^(Discarded weight|td truncation estimate)' "$name/nrg.log" | tr '\n' ' ' || true)
  echo "$case/$name: ${summary:-no summary}($(($(date +%s) - start)) s)"
done < runs
