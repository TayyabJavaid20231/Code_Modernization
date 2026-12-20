#!/bin/sh
set -eu

# Pass matching C11 and C++ build directories with HDF5 disabled.
port=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
c_build=$(CDPATH= cd -- "$1" && pwd)
cpp_build=$(CDPATH= cd -- "$2" && pwd)
build=$(mktemp -d)
trap 'rm -rf -- "$build"' EXIT
cd "$build"
"${CC:-cc}" -std=c11 -O0 -Wall -Wextra -Wpedantic -Werror -ffp-contract=off \
    -I"$port/../nscouette_c" -c "$port/tests/c11_reference.c"
# The C entry point is excluded. Its original unit implementations are linked directly.
set --
for module in control initial fields checkpoint diagnostics nonlinear step params fd_init fft snapshot; do
    set -- "$@" "$c_build/$module.o"
done
for unit in params fft fields solver_units; do
    mkdir "$unit"
    "${CXX:-c++}" -std=c++20 -O0 -Wall -Wextra -Wpedantic -Werror -ffp-contract=off \
        ${SANITIZER_FLAGS:-} -I"$port" "$port/tests/test_$unit.cpp" c11_reference.o \
        "$@" "$cpp_build/libnscouette.a" -lfftw3 ${LAPACK_LIBS:--llapack -lblas} -lm -o "$unit/check"
    (cd "$unit" && ./check)
done
