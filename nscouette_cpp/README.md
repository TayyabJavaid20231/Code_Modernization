# nsCouette C++20

This C++20 solver simulates incompressible, isothermal Taylor–Couette flow in serial. It follows the C11 solver's time-step sequence and supports fixed and adaptive time stepping, fresh initialization, checkpoint/restart, text diagnostics, and optional HDF5/XDMF snapshots. It provides both a command-line executable and a static library. Source files are in `src/`, headers are in `include/`, and comparison tests are in `tests/`.

## Build

Install CMake 3.22 or later, a C++20 compiler, pkg-config, FFTW3, and LP64 BLAS/LAPACK. Install the HDF5 C development libraries for snapshot output. A parallel HDF5 installation also requires MPI development headers and libraries. Run these commands from the workspace directory that contains `nscouette_cpp/`.

```sh
cmake -S nscouette_cpp -B nscouette_cpp/build -DCMAKE_BUILD_TYPE=Release
cmake --build nscouette_cpp/build --parallel 1
```

The build produces `nscouette_cpp/build/libnscouette.a` and `nscouette_cpp/build/nsCouette`. For HDF5/XDMF, configure a separate `nscouette_cpp/build-hdf5` directory with `-DHDF5IO=ON`. On Linux, CMake also searches for the versioned LP64 runtime libraries `liblapack.so.3` and `libblas.so.3`. Use `-DNSCOUETTE_LAPACK_LIBRARIES='/path/to/liblapack.so.3;/path/to/libblas.so.3'` to specify another installation. The existing Makefile also works. Use `make -C nscouette_cpp BUILD_DIR=build-make` for a separate Make build.

## Run `tc0042`

From `nscouette_cpp/`, use the [local `tc0042` example](examples/tc0042/). The CLI reads the namelists from standard input and writes its results in the run directory.

```sh
mkdir -p build/run/tc0042
(cd build/run/tc0042 &&
  ../../nsCouette < ../../../examples/tc0042/nsCouette.in)
```

The example is configured for up to 100,000 time steps. For a shorter run, copy the input and lower `numsteps`. Run the Gnuplot scripts from the run directory to plot the diagnostics.

## Library use

Link the CMake target `nscouette` and include `nscouette.h`. When linking the archive directly, add the `include/` directory to the compiler's search path and link FFTW3, LP64 LAPACK/BLAS, and the HDF5 C library if enabled. Use `nscouette::run(input)` for the CLI call sequence, or use `read_configuration(input, config)` before calling `run(config)` to adjust the parsed parameters. The library borrows the input stream and copies the configuration. Run operations use the process's current working directory, standard streams and FFTW planner. Serialize them within a process. [Public header](include/nscouette.h)

`RunResult::status` reports success or the failure class. On failure, `failure` identifies the operation and earlier output files can remain. On success, the result owns the grid and final fields and reports the last step, steps computed by this call, simulation time and step size. Spectral arrays use `radial + mode * nr` with the azimuthal mode varying fastest. Borrowed views are valid until their storage is replaced or destroyed.

The [standalone consumer](tests/test_consumer.cpp) and [migration record](state.md) give build and verification commands.
