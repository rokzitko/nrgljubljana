#!/bin/sh
# Render the figures of the examples: for every CASE/figure*-settings.json, CASE/figure*.png (and the figure.json it
# was rendered from, figure*.json, which is not tracked). Needs node and python3 with matplotlib, and the solver
# outputs of the examples (./run.sh CASE). Usage: ./figures.sh [CASE...]
#
# A settings file holds the viewer state (view, style, figure; as in figure.json) and "run": the run directory of the
# figure relative to CASE. Paths in the state (compared runs, sweep pattern, thermodynamics) are relative to this
# directory, as in the viewer started with "nrgflow ." here.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
cd "$here"
[ $# -gt 0 ] || set -- $(ls -d [0-9]*/ | tr -d /)
for case in "$@"; do
  for s in "$case"/figure*-settings.json; do
    [ -f "$s" ] || continue
    out=${s%-settings.json}
    run=$(node -e 'console.log(JSON.parse(require("fs").readFileSync(process.argv[1], "utf8")).run || ".")' "$s")
    node ../test/headless.js "$case/$run" "$out.json" "$s" .
    python3 ../python/flowfigure.py "$out.json" -o "$out.png" --dpi 150
  done
done
