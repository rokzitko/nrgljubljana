#!/bin/sh
# Run one example: ./run.sh 02_kondo_s12 [bindir]
# Writes the solver outputs into the example directory. bindir defaults to the tools on PATH.
#
# An example with a file 'zvalues' (twist parameters z) is a z-averaged thermodynamics calculation: param is run
# once per z in z<value>/, the reference calculation ref.param (conduction band only) in ref/z<value>/, and tdavg
# averages the td files with the reference subtracted into td-avg.dat (provenance record td-avg.json).
#
# An example with a file 'sweep' (a parameter name followed by its values, e.g. "delta -0.004 0 0.004") is a
# parameter sweep: param is run once per value in <name><value>/, with the parameter replaced.
set -eu
case=${1:?usage: run.sh CASE [BINDIR]}
bindir=${2:-}
NRG=${bindir:+$bindir/}nrg
INIT=${bindir:+$bindir/}nrginit++
INST=${bindir:+$bindir/}instantiate
TDAVG=${bindir:+$bindir/}tdavg

# solve in the current directory, from ./param
solve() {
  case $(sed -n 's/^symtype=//p' param) in
    SP2K*) "$INST" --spin1-kondo > init.log 2>&1 ;;
    *) "$INIT" > init.log 2>&1 ;;
  esac
  "$NRG" > nrg.log 2>&1
}

cd "$(dirname "$0")/$case"
if [ -f sweep ]; then
  set -- $(cat sweep)
  name=$1; shift
  for v in "$@"; do
    mkdir -p "$name$v"
    sed "s/^$name=.*/$name=$v/" param > "$name$v/param"
    grep -q "^$name=$v\$" "$name$v/param" || { echo "$case: no line $name= in param" >&2; exit 1; }
    (cd "$name$v" && solve)
    echo "$case: $name=$v done"
  done
elif [ -f zvalues ]; then
  for z in $(cat zvalues); do
    for kind in . ref; do
      src=param; [ "$kind" = ref ] && src=ref.param
      mkdir -p "$kind/z$z"
      sed "s/^z=.*/z=$z/" "$src" > "$kind/z$z/param"
      (cd "$kind/z$z" && solve)
    done
    echo "$case: z=$z done"
  done
  : > td.dat; : > td-ref.dat
  for z in $(cat zvalues); do cat "z$z/td" >> td.dat; cat "ref/z$z/td" >> td-ref.dat; done
  "$TDAVG" -c -j > tdavg.log 2>&1
else
  solve
fi
echo "$case: done"
