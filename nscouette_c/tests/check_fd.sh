#!/bin/sh
set -eu

port_dir=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
build_dir=$(mktemp -d)
trap 'rm -rf -- "$build_dir"' EXIT
cd "$build_dir"

"${FC:-gfortran}" -std=f2008 -O0 -fcheck=all -ffp-contract=off -c \
    "$port_dir/../nscouette/mod_fdInit.f90" "$port_dir/tests/fd_reference.f90"
"${CC:-cc}" -std=c11 -O0 -Wall -Wextra -Wpedantic -Werror -ffp-contract=off \
    -I"$port_dir/include" -c "$port_dir/src/fd_init.c" "$port_dir/tests/test_fd_init.c"
"${FC:-gfortran}" -o test_fd_init mod_fdInit.o fd_reference.o fd_init.o test_fd_init.o -lm
./test_fd_init
