#!/bin/sh
set -eu
src=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
bin=$(python3 -c 'from pathlib import Path; import shutil; print(Path(shutil.which("nrg")).resolve().parent)')
out=${1:-out}
mkdir "$out" # insist on a fresh directory
cd "$out"
cp "$src/param" .
"$bin/nrg-hook-build" "$src/probe.cc" -o probe.so
"$bin/nrginit++" > init.log
"$bin/nrg" --hook ./probe.so > nrg.log
test -f DONE
