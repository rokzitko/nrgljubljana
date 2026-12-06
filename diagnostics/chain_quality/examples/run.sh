#!/bin/sh
# Chain-quality example: ./run.sh [bindir]
# Asymmetric tabulated hybridization with a resonance at omega=0.02 (band=asymode). Prepares FSOL.dat/FSOLNEG.dat
# with adapt, computes the stars (tri=cpp) for z = 1/4, ..., 1 with nrginit++ and the Wilson chains with a short nrg
# run (dumpflow records them in flow.json), and checks them with chaincheck.py against Delta.dat and against a
# deliberately distorted copy. Outputs in 01_asymmetric_bath/, the figure in figure.png.
set -eu
bindir=${1:-}
ADAPT=${bindir:+$bindir/}adapt
INIT=${bindir:+$bindir/}nrginit++
NRG=${bindir:+$bindir/}nrg
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$here/01_asymmetric_bath"
cd "$here/01_asymmetric_bath"
python3 - <<'PY'
import numpy as np
# Gamma(omega) = 0.05 (1 + 0.6 omega) + Lorentzian of width 0.005 at omega = 0.02, on a logarithmic mesh
w = np.concatenate([-np.geomspace(1, 1e-8, 800), np.geomspace(1e-8, 1, 800)])
g = 0.05 * (1 + 0.6 * w) + 0.05 * 0.005**2 / ((w - 0.02)**2 + 0.005**2)
np.savetxt("Delta.dat", np.c_[w, g])
np.savetxt("Delta_distorted.dat", np.c_[w, g * (1 + 0.05 * np.tanh(w / 1e-3))])  # 5% particle-hole distortion
PY
cp ../param .
"$ADAPT" P > adaptP.log 2>&1
"$ADAPT" N > adaptN.log 2>&1
for i in 1 2 3 4; do
  mkdir -p z$i
  sed "s/^z=.*/z=$(awk "BEGIN { print $i/4 }")/" param > z$i/param
  cp Delta.dat FSOL.dat FSOLNEG.dat z$i/
  (cd z$i && "$INIT" > init.log 2>&1 && "$NRG" > nrg.log 2>&1)
done
cc="python3 $here/../chaincheck.py --dos"
$cc Delta.dat --tol 0.01 --out star.dat z1/data z2/data z3/data z4/data | tee star.log
$cc Delta.dat --tol 0.01 --out chain.dat --plot "$here/figure.png" z1 z2 z3 z4 | tee chain.log
$cc Delta_distorted.dat --tol 0.01 --out distorted.dat z1 z2 z3 z4 | tee distorted.log || true
$cc Delta.dat --tol 0.01 --out nz1.dat z4 | tee nz1.log || true
