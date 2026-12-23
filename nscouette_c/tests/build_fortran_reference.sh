#!/bin/sh
set -eu

src_dir=$(CDPATH= cd -- "$(dirname -- "$0")/../../nscouette" && pwd)
mkdir -p "$1"
cd "$1"

# These flag variables are compiler argument lists.
"${CC:-cc}" ${CFLAGS:--O0} -c "$src_dir/getcpu.c"
if [ "${HDF5IO:-no}" = yes ]; then
    set -- -DHDF5IO -I"${HDF5_REFERENCE_INCLUDE:-/usr/include/hdf5/openmpi}"
    hdf_source="$src_dir/mod_hdf5io.f90"
    hdf_object=mod_hdf5io.o
    hdf_libs=${HDF5_REFERENCE_LIBS:--L/usr/lib/aarch64-linux-gnu/hdf5/openmpi -lhdf5_fortran -lhdf5}
else
    set --
    hdf_source=
    hdf_object=
    hdf_libs=
fi

"${FC:-mpifort}" ${FFLAGS:--O0} -cpp -DSTD_CODE -I"${FFTW_INCLUDE_DIR:-/usr/include}" \
    -fallow-argument-mismatch -ffp-contract=off "$@" -c \
    "$src_dir/mod_getcpu.f90" "$src_dir/wctimerclass.f90" "$src_dir/mod_fftw.f90" \
    "$src_dir/mod_fdInit.f90" "$src_dir/mod_params.f90" "$src_dir/mod_vars.f90" \
    "$src_dir/mod_myMpi.f90" ${hdf_source:+"$hdf_source"} "$src_dir/mod_inOut.f90" \
    "$src_dir/mod_nonlinear.f90" "$src_dir/mod_timeStep.f90" "$src_dir/nsCouette.f90" \
    "$src_dir/perfdummy.f90"
# Library flags are word lists, just as in the repository Makefile.
"${FC:-mpifort}" -o nsCouette-ref nsCouette.o wctimerclass.o mod_getcpu.o getcpu.o \
    mod_fftw.o mod_fdInit.o mod_params.o mod_vars.o mod_myMpi.o $hdf_object \
    mod_inOut.o mod_nonlinear.o mod_timeStep.o perfdummy.o $hdf_libs -lfftw3 \
    ${LAPACK_LIBS:--llapack -lblas} -lm
