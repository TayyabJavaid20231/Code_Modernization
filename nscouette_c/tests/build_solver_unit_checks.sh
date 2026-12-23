#!/bin/sh
set -eu

port_dir=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
c_build=$(CDPATH= cd -- "$2" && pwd)
if [ -f "$c_build/CMakeFiles/nsCouette.dir/src/fields.c.o" ]; then
    c_objects="$c_build/CMakeFiles/nsCouette.dir/src"
    suffix=.c.o
else
    c_objects="$c_build"
    suffix=.o
fi
cd "$1"

"${FC:-mpifort}" -O0 -c "$port_dir/tests/fields_reference.f90" "$port_dir/tests/solver_units_reference.f90"
"${CC:-cc}" -std=c11 -O0 -Wall -Wextra -Wpedantic -Werror -I"$port_dir/include" -c \
    "$port_dir/tests/test_fields.c" "$port_dir/tests/test_solver_units.c"
"${FC:-mpifort}" -o check-fields "$c_objects/fields$suffix" test_fields.o fields_reference.o \
    mod_inOut.o mod_myMpi.o mod_vars.o mod_params.o mod_fftw.o perfdummy.o -lfftw3 \
    ${LAPACK_LIBS:--llapack -lblas} -lm
set --
for module in fields initial fft fd_init step nonlinear diagnostics control params snapshot; do
    set -- "$@" "$c_objects/$module$suffix"
done
"${FC:-mpifort}" -o check-solver-units test_solver_units.o solver_units_reference.o \
    "$@" mod_timeStep.o mod_nonlinear.o mod_fdInit.o \
    mod_inOut.o mod_myMpi.o mod_vars.o mod_params.o mod_fftw.o perfdummy.o -lfftw3 \
    ${LAPACK_LIBS:--llapack -lblas} -lm
