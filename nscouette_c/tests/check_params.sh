#!/bin/sh
set -eu

port_dir=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
build_dir=$(mktemp -d)
trap 'rm -rf -- "$build_dir"' EXIT
cd "$build_dir"

"${FC:-gfortran}" -cpp -DSTD_CODE -std=gnu -O0 -fcheck=all -ffp-contract=off -c \
    "$port_dir/../nscouette/mod_params.f90" "$port_dir/tests/params_reference.f90"
"${CC:-cc}" -std=c11 -O0 -Wall -Wextra -Wpedantic -Werror -ffp-contract=off \
    -I"$port_dir/include" -c "$port_dir/src/params.c" "$port_dir/tests/test_params.c"
"${FC:-gfortran}" -o test_params mod_params.o params_reference.o params.o test_params.o -lm
./test_params
