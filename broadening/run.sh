#!/usr/bin/env bash
set -eu

here=$(cd -- "$(dirname -- "$0")" && pwd)
model=${1:-resonant-level}
preset=${2:-quick}
field=${3:-0}
case "$model" in
  resonant-level) temperature=${4:-1e-6}; alpha=1; linear=() ;;
  siam) temperature=${4:-1e-5}; alpha=1.5; linear=(-x "${GAMMA_T:-0.3}") ;;
  *) echo 'Choose resonant-level or siam.' >&2; exit 2 ;;
esac
case "$preset" in
  quick) nz=${NZ:-4}; lambda=${LAMBDA:-2.5}; keep=${KEEP:-256} ;;
  converged) nz=${NZ:-16}; lambda=${LAMBDA:-2}; keep=${KEEP:-768} ;;
  *) echo 'Choose quick or converged.' >&2; exit 2 ;;
esac

export MKL_NUM_THREADS=${MKL_NUM_THREADS:-1}
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}
export OPENBLAS_NUM_THREADS=${OPENBLAS_NUM_THREADS:-1}
default_initializer=nrginit++
if [[ -n ${NRG_MATH_KERNEL:-} ]]; then
  default_initializer=nrginit
fi
initialize=("${NRGINIT:-$default_initializer}")
if [[ ${initialize[0]##*/} != nrginit++ && -n ${NRG_MATH_KERNEL:-} ]]; then
  initialize+=("$NRG_MATH_KERNEL")
fi
work=${WORK:-runs/$model-$preset-B$field-T$temperature}
mkdir -p "$work"
cd "$work"
for ((i=1; i<=nz; i++)); do
  mkdir -p "$i"
  z=$(awk -v i="$i" -v n="$nz" 'BEGIN {printf "%.17g", i/n}')
  sed -e "s/^z=.*/z=$z/" -e "s/^B=.*/B=$field/" -e "s/^T=.*/T=$temperature/" \
      -e "s/^Lambda=.*/Lambda=$lambda/" -e "s/^keep=.*/keep=$keep/" "$here/$model.param" > "$i/param"
  (cd "$i" && "${initialize[@]}" > init.log && "${NRG:-nrg}" > nrg.log)
done

# Use a shared plotting mesh so the fixed and adaptive curves can be compared point by point.
awk 'BEGIN {
  for (w=2; w>1e-8; w/=1.004) x[++n]=w
  for (i=1; i<=n; ++i) print -x[i], 0
  for (i=n; i>=1; --i) print x[i], 0
}' > mesh.dat
alpha=${ALPHA:-$alpha}
fixed=$(awk -v a="$alpha" -v l="$lambda" -v n="$nz" 'BEGIN {printf "%.17g", a*log(l)/n}')
for spin in u d; do
  input=spec_FDM_dens_A_d-A_d-$spin.h5
  "${BROADEN:-broaden}" -L mesh.dat ${linear[@]+"${linear[@]}"} "$input" "$nz" "$alpha" "$temperature"
  mv spec.dat adaptive-$spin.dat
  if [[ ${COMPARE_FIXED:-1} == 1 ]]; then
    "${BROADEN:-broaden}" --fixed-width -n -L mesh.dat ${linear[@]+"${linear[@]}"} "$input" "$nz" "$fixed" "$temperature"
    mv spec.dat fixed-$spin.dat
  fi
done
