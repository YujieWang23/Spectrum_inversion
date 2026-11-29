#!/usr/bin/env bash
# Compile the ERZWP reflectivity forward solver (Kennett, 1983) with gfortran.
# The single source file erzwp.f (plus the included erzwp-iso.inc) is all that
# is required; `erzwp-iso.inc` is read via a Fortran `include` statement from the
# current directory, so run this script from `forward/`.
set -e
cd "$(dirname "$0")"
mkdir -p bin
gfortran -std=legacy -O2 -o bin/erzwp erzwp.f
echo "Built forward/bin/erzwp"
