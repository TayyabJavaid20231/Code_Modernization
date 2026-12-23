#!/bin/sh
set -eu

port_dir=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
build_dir=$(mktemp -d)
trap 'rm -rf -- "$build_dir"' EXIT
cd "$build_dir"

fftw_include=${FFTW_INCLUDE_DIR:-/usr/include}
"${FC:-gfortran}" -cpp -DSTD_CODE -std=gnu -O0 -fcheck=all -ffp-contract=off -I"$fftw_include" -c \
    "$port_dir/../nscouette/mod_fftw.f90" "$port_dir/tests/fft_reference.f90"
"${CC:-cc}" -std=c11 -O0 -Wall -Wextra -Wpedantic -Werror -ffp-contract=off \
    -I"$port_dir/include" -I"$fftw_include" -c "$port_dir/src/fft.c" "$port_dir/tests/test_fft.c"
"${FC:-gfortran}" -o test_fft mod_fftw.o fft_reference.o fft.o test_fft.o -lfftw3 -lm
./test_fft
