#!/bin/sh
set -eu

port=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
build=$(mktemp -d)
trap 'rm -rf -- "$build"' EXIT
cd "$build"
set --
if [ "${WITH_FORTRAN:-no}" = yes ]; then
    "${FC:-gfortran}" -std=f2008 -O0 -fcheck=all -ffp-contract=off -c \
        "$port/../nscouette/mod_fdInit.f90" "$port/../nscouette_c/tests/fd_reference.f90"
    set -- -DCHECK_FORTRAN mod_fdInit.o fd_reference.o -lgfortran
fi
"${CC:-cc}" -std=c11 -O0 -Wall -Wextra -Wpedantic -Werror -ffp-contract=off \
    -I"$port/../nscouette_c/include" -c "$port/../nscouette_c/src/fd_init.c" -o fd_c11.o
"${CXX:-c++}" -std=c++20 -O0 -Wall -Wextra -Wpedantic -Werror -ffp-contract=off \
    ${SANITIZER_FLAGS:-} -I"$port/include" "$port/src/fd_init.cpp" "$port/tests/test_fd_init.cpp" \
    fd_c11.o "$@" -o check_fd
./check_fd
