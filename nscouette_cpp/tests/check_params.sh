#!/bin/sh
set -eu

port_dir=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
reference="$port_dir/../nscouette_c"
build_dir=$(mktemp -d)
trap 'rm -rf -- "$build_dir"' EXIT
cd "$build_dir"

"${FC:-gfortran}" -cpp -DSTD_CODE -std=gnu -O0 -fcheck=all -ffp-contract=off -c \
    "$port_dir/../nscouette/mod_params.f90" "$reference/tests/params_reference.f90"
"${CXX:-c++}" -std=c++20 ${SANITIZER_FLAGS:-} -O0 -Wall -Wextra -Wpedantic -Werror -ffp-contract=off \
    -I"$port_dir/include" -c "$port_dir/src/params.cpp" "$port_dir/tests/test_params.cpp"
"${CXX:-c++}" ${SANITIZER_FLAGS:-} -o test_params mod_params.o params_reference.o params.o test_params.o -lgfortran -lm
./test_params
