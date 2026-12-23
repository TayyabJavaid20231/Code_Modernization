#!/bin/sh
set -eu

port_dir=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
reference="$port_dir/../nscouette_c"
build_dir=$(mktemp -d)
trap 'rm -rf -- "$build_dir"' EXIT
cd "$build_dir"

fftw_include=${FFTW_INCLUDE_DIR:-/usr/include}
"${FC:-gfortran}" -cpp -DSTD_CODE -std=gnu -O0 -fcheck=all -ffp-contract=off -I"$fftw_include" -c \
    "$port_dir/../nscouette/mod_fftw.f90" "$reference/tests/fft_reference.f90"
"${CXX:-c++}" -std=c++20 ${SANITIZER_FLAGS:-} -O0 -Wall -Wextra -Wpedantic -Werror -ffp-contract=off \
    -I"$port_dir/include" -I"$fftw_include" -c "$port_dir/src/fft.cpp" "$port_dir/tests/test_fft.cpp"
"${CXX:-c++}" ${SANITIZER_FLAGS:-} -o test_fft mod_fftw.o fft_reference.o fft.o test_fft.o -lfftw3 -lgfortran -lm
./test_fft
