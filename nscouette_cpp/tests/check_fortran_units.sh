#!/bin/sh
set -eu

# Pass the output directories of the Fortran reference and the C++ build.
port=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
reference=$(CDPATH= cd -- "$1" && pwd)
cpp_build=$(CDPATH= cd -- "$2" && pwd)
build=$(mktemp -d)
trap 'rm -rf -- "$build"' EXIT
cd "$build"
"${FC:-mpifort}" -O0 -ffp-contract=off -I"$reference" -c \
    "$port/../nscouette_c/tests/fields_reference.f90" \
    "$port/../nscouette_c/tests/solver_units_reference.f90"

set --
for module in mod_timeStep mod_nonlinear mod_fdInit mod_inOut mod_myMpi mod_vars mod_params mod_fftw perfdummy; do
    set -- "$@" "$reference/$module.o"
done
for unit in fields solver_units; do
    "${CXX:-c++}" -std=c++20 -O0 -Wall -Wextra -Wpedantic -Werror -ffp-contract=off \
        -I"$port/include" -c "$port/tests/test_$unit.cpp"
    "${FC:-mpifort}" -o "$unit" "test_$unit.o" "${unit}_reference.o" "$@" \
        "$cpp_build/libnscouette.a" -lstdc++ -lfftw3 ${LAPACK_LIBS:--llapack -lblas} -lm
    "./$unit"
done
