# nsCouette C11

This standalone serial solver simulates incompressible, isothermal Taylor–Couette flow. It supports fixed and adaptive time stepping, fresh initialization, checkpoint/restart, and text diagnostics for energy, torque, and probes. An optional HDF5 build writes field snapshots and XDMF metadata. Source files are in `src/`, headers are in `include/`, and comparison tests are in `tests/`.

## Build

Install CMake 3.22 or later, a C11 compiler, pkg-config, FFTW3, and LP64 BLAS/LAPACK. Install the HDF5 C development libraries for snapshot output. A parallel HDF5 installation also requires MPI development headers and libraries. Run these commands from the workspace directory that contains `nscouette_c/`.

```sh
cmake -S nscouette_c -B nscouette_c/build -DCMAKE_BUILD_TYPE=Release
cmake --build nscouette_c/build --parallel 1
```

The executable is `nscouette_c/build/nsCouette`. For HDF5/XDMF, configure a separate `nscouette_c/build-hdf5` directory with `-DHDF5IO=ON`. On Linux, CMake also searches for the versioned LP64 runtime libraries `liblapack.so.3` and `libblas.so.3`. Use `-DNSCOUETTE_LAPACK_LIBRARIES='/path/to/liblapack.so.3;/path/to/libblas.so.3'` to specify another installation. The existing Makefile also works. Use `make -C nscouette_c BUILD_DIR=build-make` for a separate Make build.

## Run `tc0042`

From `nscouette_c/`, use the [local `tc0042` example](examples/tc0042/). The solver reads the namelists from standard input and writes its results in the run directory.

```sh
mkdir -p build/run/tc0042
(cd build/run/tc0042 &&
  ../../nsCouette < ../../../examples/tc0042/nsCouette.in)
```

The example is configured for up to 100,000 time steps. For a shorter run, copy the input and lower `numsteps`. Run the Gnuplot scripts from the run directory to plot the diagnostics. See the [verification record](state.md) for unit tests and comparisons against the original Fortran solver.
