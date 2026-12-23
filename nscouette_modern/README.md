# nsCouette with MPI and Kokkos

This solver uses the serial C++20 implementation as its numerical and file-format reference. MPI partitions Fourier modes for radial solves and radius planes for nonlinear FFTs. Kokkos schedules local work on CPUs, where FFTW and LP64 BLAS/LAPACK operate on host buffers. It supports fixed and adaptive time stepping, restart with a different supported rank count, text diagnostics, and optional HDF5/XDMF snapshots. Source files are in `src/`, headers are in `include/`, and tests are in `tests/`.

## Build

Install CMake 3.22 or later, a C++20 compiler, MPI, Kokkos 4 or later with a host backend, FFTW3, LP64 BLAS/LAPACK, and pkg-config. Select a threaded Kokkos host backend for multiple threads per rank. Run these commands from the workspace directory that contains `nscouette_modern/`.

```sh
cmake -S nscouette_modern -B nscouette_modern/build -DCMAKE_BUILD_TYPE=Release
cmake --build nscouette_modern/build --parallel 1
```

The build produces `nscouette_modern/build/nsCouette` and `nscouette_modern/build/libnscouette.a`. With a separate Kokkos prefix, pass `-DCMAKE_PREFIX_PATH=/path/to/kokkos`. Use `-DCMAKE_CXX_COMPILER=mpicxx` to select the MPI compiler wrapper if needed. When only versioned LAPACK/BLAS libraries are installed, pass `-DNSCOUETTE_LAPACK_LIBRARIES='/path/to/liblapack.so.3;/path/to/libblas.so.3'`. Install the HDF5 C development libraries and configure `nscouette_modern/build-hdf5` with `-DHDF5IO=ON` for snapshots.

This VM uses `-DNSCOUETTE_LAPACK_LIBRARIES='/usr/lib/aarch64-linux-gnu/liblapack.so.3;/usr/lib/aarch64-linux-gnu/libblas.so.3'`. The tested snapshot configuration also sets `-DHDF5_C_COMPILER_EXECUTABLE=/usr/bin/h5pcc`.

## Run `tc0042`

From `nscouette_modern/`, use the [local `tc0042` example](examples/tc0042/) with four MPI ranks and one Kokkos thread per rank.

```sh
mkdir -p build/run/tc0042
(cd build/run/tc0042 &&
  mpiexec -n 4 ../../nsCouette --kokkos-num-threads=1 \
  < ../../../examples/tc0042/nsCouette.in)
```

The example is configured for up to 100,000 time steps. For a shorter run, copy the input and lower `numsteps`. Run the Gnuplot scripts from the run directory to plot the diagnostics. Give each MPI rank enough cores for its Kokkos threads.

The executable accepts the same namelists, optional `radial_distribution.in` and restart files as the serial C++ solver. Rank zero reads and writes files in its working directory. Restart data are distributed by global Fourier mode, so a saved run can be continued with a different supported rank count. The current rank limit is `1 <= ranks <= min(n_r, m_f)`, with additional limits from the integer counts and displacements of the MPI collectives. Use the same binary and ABI across ranks. CUDA and HIP kernels are outside this implementation.

## Library

Link the CMake target `nscouette` and include `nscouette.h`. Initialize MPI with `MPI_THREAD_FUNNELED` or higher and initialize Kokkos. All ranks in the intracommunicator call `nscouette::run(config, comm)` or `nscouette::run(input, comm)` on the MPI initialization thread. Rank zero supplies the configuration or input stream. All ranks receive the run status and timestep metadata. On success, rank zero receives the complete fields and other ranks receive the fields they own. `Fields::mode_begin` gives the global index of their first Fourier mode. Each mode occupies a contiguous `nr`-element radial column. [Public header](include/nscouette.h)

## Verification

Run the exact distribution checks and compare with an independent C++ serial executable.

```sh
ctest --test-dir nscouette_modern/build -j1 --output-on-failure
python3 nscouette_modern/tests/compare_serial.py \
  /path/to/serial/nsCouette nscouette_modern/build/nsCouette
```

The Python driver accepts launcher options via `--mpi-args`, an inter-run cooldown via `--cooldown` and `--h5diff /path/to/h5diff` when both executables have HDF5 enabled. See the [modernization record](analysis/README.md) for reproduction commands, results, graphs and measurements.
