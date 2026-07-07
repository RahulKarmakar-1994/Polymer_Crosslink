#!/bin/bash
# Shared local environment for the MC/MD examples.
#
# Source this once in a shell before running any folder:
#   source ../../env.sh     # when inside one of the simulation folders
# or:
#   source env.sh           # from the repository root

export LAMMPS_BIN="${LAMMPS_BIN:-/Users/rahulkarmakar/Downloads/lammps-2Aug2023/src/lmp_serial}"
export PATH="$(dirname "$LAMMPS_BIN"):$PATH"
