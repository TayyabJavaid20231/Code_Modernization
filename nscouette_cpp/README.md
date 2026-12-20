# nsCouette C++20

This directory contains the standard serial solver. It follows the C11 module boundaries and time-step sequence. The executable reads the six original namelists from standard input and uses its working directory for diagnostics, restart files and snapshots.

Build the static library and CLI with a C++20 compiler, FFTW3 and LP64 BLAS/LAPACK.

```sh
make -C nscouette_cpp -j1
```

The build produces `nscouette_cpp/build/libnscouette.a` and `nscouette_cpp/build/nsCouette`. Add `HDF5IO=yes` to build both with HDF5/XDMF snapshots in `nscouette_cpp/build-hdf5`. The Makefile accepts `BUILD_DIR`, `CXX`, `CXXFLAGS`, `FFTW_LIBS`, `LAPACK_LIBS`, `HDF5_CFLAGS` and `HDF5_LIBS` overrides. Use a distinct build directory for each compiler and HDF5 configuration.

Run from a directory for the output files. Set `workspace` to the directory containing `nscouette_cpp`.

```sh
mkdir -p run
cd run
"$workspace/nscouette_cpp/build/nsCouette" < "$workspace/nscouette/input_nsCouette"
```

## Library use

Include [nscouette.h](nscouette.h) and link `libnscouette.a` followed by FFTW3, LP64 LAPACK/BLAS and the serial HDF5 library if enabled. Use `nscouette::run(input)` for the CLI call sequence, or use `read_configuration(input, config)` before calling `run(config)` to adjust the parsed parameters. The library borrows the input stream and copies the configuration. Run operations use the process's current working directory, standard streams and FFTW planner. Serialize them within a process.

`RunResult::status` reports success or the failure class. On failure, `failure` identifies the operation and earlier output files can remain. On success, the result owns the grid and final fields and reports the last step, steps computed by this call, simulation time and step size. Spectral arrays use `radial + mode * nr` with the azimuthal mode varying fastest. Borrowed views are valid until their storage is replaced or destroyed.

The [standalone consumer](tests/test_consumer.cpp) and [migration record](state.md) give build and verification commands.
