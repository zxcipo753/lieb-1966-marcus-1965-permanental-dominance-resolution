#!/bin/sh
set -eu
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
CDPATH=
cd "$(dirname "$0")"
printf '%s\n' 'Split cubic blocks, exact finite certificate' 'Rational constants and polynomial checks'
python3 -I -B -S check_constants.py
printf '%s\n' 'Finite edge enclosures'
python3 -I -B -S check_edges.py
printf '%s\n' 'PASS. All finite calculations for the cubic comparison succeeded.'
