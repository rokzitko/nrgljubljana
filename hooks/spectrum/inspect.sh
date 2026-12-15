#!/bin/sh
set -eu
cd "${1:-out}"
for file in even_*.dat odd_*.dat; do
  [ -f "$file" ] || continue
  echo "$file"
  awk 'NR==FNR {last=$1; next} $1==last {print}' "$file" "$file"
done
