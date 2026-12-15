#!/bin/sh
set -eu
cd "${1:-out}"
cat truncation.dat
echo "Non-singleton energy clusters:"
cat clusters.dat
echo "See members.dat for their multiplets."
