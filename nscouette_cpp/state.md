# nsCouette C++20 migration status

The primary reference is the serial C11 source and test snapshot recorded in [reference.sha256](reference.sha256) before porting. The manifest records the current source and header locations and accounts for layout-related edits to license paths, build rules, and test launchers. Verify it from the workspace with `(cd nscouette_c && sha256sum -c ../nscouette_cpp/reference.sha256)`. The secondary reference is the original Fortran at `353b87d6c96f14ac874e57bf5ef38d10ced0a38b`. The local tutorial input already has edits. The Fortran checks use the source modules and generated test inputs. See [the C11 record](../nscouette_c/state.md) for the original tolerances, commands, and known differences from Fortran.

Reference and port host is AArch64 Linux with GCC/G++ 13.3.0, Clang/Clang++ 18.1.3, GNU Fortran 13.3.0, FFTW 3.3.10, system LP64 LAPACK/BLAS 3.12.0, and HDF5 1.10.10. Use `-ffp-contract=off` throughout, `-O0` for the standalone reference checks, and `-O2 -Werror` for normal compiler builds. The host needs `LAPACK_LIBS='-l:liblapack.so.3 -l:libblas.so.3'`. Use one build job and allow 20 seconds between larger build and verification batches.

Acceptance uses the C11 implementation. The paired unit checks use the same inputs as the existing unit drivers, and the CLI comparisons cover fixed and adaptive runs, cross-restarts and optional HDF5/XDMF. Fortran drivers are available for optional investigation.

| C11 → C++ files | Phase | Result |
| --- | --- | --- |
| `fd_init.c/.h` → `fd_init.cpp/.h` | Radial finite differences, spans and vector scratch | Passed direct C11 and Fortran comparisons, including padded strides and rejection with untouched outputs. ASan/UBSan passed with leak detection disabled in the sandbox. |
| `params.c/.h` → `params.cpp/.h` | Grid construction and radial files | Passed C11 and Fortran comparisons for defaults, dimensions, coordinates, radial list syntax and retained grid on failure. |
| `fft.c/.h` → `fft.cpp/.h` | FFTW workspace ownership and transforms | Passed C11 and Fortran cases for padded and unpadded shapes, odd dimensions, Nyquist handling, derivatives, plan reuse and rejected replacement. |
| `fields.c/.h` → `fields.cpp/.h` | Fields, modes and serial transpose | Passed the direct C11 check for exact modes and transpose, rejected initialization and successful replacement. |
| `initial.c/.h` → `initial.cpp/.h` | Base flow and perturbations | Passed direct C11 comparison of all initial velocity coefficients. |
| `step.c/.h` → `step.cpp/.h` | Radial setup, LU, boundary conditions and advancement | Passed direct C11 comparison of the predictor pressure and velocity. Verified rejected time-step preparation and adaptive refactorization. |
| `nonlinear.c/.h` → `nonlinear.cpp/.h` | Nonlinear coefficients and CFL | Passed direct C11 comparison of all nonlinear coefficients and CFL. |
| `control.c/.h`, `checkpoint.c/.h` and `diagnostics.c/.h` → corresponding C++ units | Namelist, checkpoint and diagnostics | Passed C11 CLI workflow checks for fixed and adaptive time steps, diagnostics, mode 1 restart in both directions, mode 2 resizing, radial redistribution and truncated checkpoint handling. |
| `snapshot.c/.h` → `snapshot.cpp/.h` | Optional serial HDF5/XDMF | Passed C11 CLI comparison with HDF5 enabled, including periodic coordinates, snapshot arrays, time, setup and XDMF references. |
| `main.c` → `solver.cpp`, `nscouette.h`, `main.cpp` | Static library, original call order and CLI | GCC and Clang CLI builds and paired runs passed. The standalone GCC consumer linked against the archive and verified parsed configuration, two fixed steps, final fields and invalid configuration status. |

## Ownership and behavior

| Unit | Storage, borrows and release |
| --- | --- |
| Radial finite differences | The caller supplies mutually disjoint spans and explicit column strides. The recurrence owns one local vector. Validation and scratch allocation precede all writes. Input, column padding and outputs on failure are preserved. |
| Parameters, grid and fields | `Grid` and `Fields` own vectors. Construction uses a local replacement, so failure preserves the previous allocation and its views. Successful replacement and vector resizing invalidate affected views. Radial input streams use checked close and local ownership. Transpose borrows compact disjoint spans. |
| FFT | `Fft` exclusively owns one workspace. Aligned allocations use `fftw_free` and plans use `fftw_destroy_plan`. Plans are declared after the referenced allocations so they are destroyed first. A failed initialization leaves the current workspace and shape intact. A successful replacement invalidates the borrowed shape. Transform buffers are disjoint and caller-owned. FFTW real/imaginary pairs are read and written at the library boundary. |
| Initial and nonlinear terms | Initial flow owns local transform buffers. Each nonlinear workspace owns its FFT and packed vectors for seven sample planes and two spectra. The per-plane spans refer to disjoint slices and are used within one operation. An optional CFL pointer is written after successful evaluation and a nullable diagnostics pointer is borrowed for probes. |
| Time stepping | `TimeStepper` is exclusively owned and holds derivative bands, integration row, factors, pivots, influence coefficients, old values and scratch. The fixed arrays hold the two wall matrices and local boundary vectors. Derivative and integration views are valid for its lifetime. Pressure and velocity views use disjoint slices, while a solve stages both real and imaginary RHS columns before writing its output. LAPACK sees LP64 dimensions and real buffers. Invalid time steps leave the factors intact. A failed factorization requires a successful preparation before advancement. |
| Checkpoint and diagnostics | Scoped owners close files on early exits. Explicit closes surface I/O failures. Checkpoints serialize ten native doubles in the original order and publish restart metadata after coefficient output. A failed load can partially populate the internal fields, which are discarded by the solver before returning failure. Diagnostics own probe streams, energy streams and the energy work vector. |
| Snapshots | Scoped HDF5 handles match each create with the corresponding close. Coordinates and slabs borrow local vector storage. The XDMF stream and all HDF5 handles close before publishing the temporary files. |
| Library | The caller keeps its input stream and configuration. A successful result owns all returned arrays. Names, file formats, current-directory behavior and solver call order follow the C11 executable. Successful result views follow the value types' storage lifetimes. |

`Fft` and `TimeStepper` cannot be copied or moved. Their contexts can be used repeatedly, and the stepper's exclusive owning pointer can be transferred without moving the object. Tests exercise repeated construction, replacement, failed validation and destruction. Heap exhaustion and an actual FFTW planner failure were not injected.

## Comparison commands

Run these commands from the workspace. On this host the versioned LP64 libraries need the override shown below. Leave `LAPACK_LIBS` unset for systems with development linker names.

```sh
export LAPACK_LIBS='-l:liblapack.so.3 -l:libblas.so.3'
c_build=$(mktemp -d)
cpp_build=$(mktemp -d)

make -C nscouette_c -j1 BUILD_DIR="$c_build" CC=gcc CFLAGS='-O2 -Werror'
sleep 20
make -C nscouette_cpp -j1 BUILD_DIR="$cpp_build" CXX=g++ CXXFLAGS='-O2 -Werror'
sleep 20
sh nscouette_cpp/tests/check_fd.sh
sh nscouette_cpp/tests/check_units.sh "$c_build" "$cpp_build"
python3 nscouette_c/tests/compare_solver.py "$c_build/nsCouette" "$cpp_build/nsCouette"

g++ -std=c++20 -I nscouette_cpp/include nscouette_cpp/tests/test_consumer.cpp \
    "$cpp_build/libnscouette.a" -lfftw3 $LAPACK_LIBS -o "$cpp_build/consumer"
input="$PWD/nscouette/input_nsCouette"
mkdir "$cpp_build/consumer-run"
(cd "$cpp_build/consumer-run" && ../consumer < "$input")
```

The standalone radial driver compares C11 by default and can also compare Fortran with `WITH_FORTRAN=yes`. The grid and FFT drivers can also be run with the Fortran oracles using `check_params.sh` and `check_fft.sh`. Those standalone checks and the exact field-layout comparison passed. The full Fortran solver comparison was outside acceptance scope.

For HDF5, build the C11 and C++ variants in separate directories with `HDF5IO=yes` and use the same CLI comparison with `--hdf5`. The Clang run used `CC=clang`, `CXX=clang++`, serial headers extracted from Ubuntu's `libhdf5-dev` package, and `HDF5_LIBS=-l:libhdf5_serial.so.103`.

The direct unit checks feed the same data to the C11 and C++ operations. The C11 adapters are test-only and use the same scalar and array layouts as the Fortran oracles. Radial and grid results use `64 * DBL_EPSILON * max(1, abs(reference))`, and FFT components use `256 * DBL_EPSILON * max(1, abs(reference))`. Layouts, status values, dimensions and untouched data are checked exactly in the relevant unit tests. Initial conditions, nonlinear values, CFL and predictor velocity and pressure use the tolerances in [the solver-unit driver](tests/test_solver_units.cpp). The CLI suite uses the original velocity, pressure and diagnostic tolerances from the [C11 verification record](../nscouette_c/state.md).

## Sanitizer verification

The GCC ASan/UBSan build passed the direct C11 radial, grid, FFT, field and solver-unit comparisons and the full CLI comparison. The instrumented HDF5 snapshot module was linked with the sanitized solver and passed the HDF5/XDMF CLI comparison as well. Both sanitizer runs used `-O1 -g` and disabled floating-point contraction.

Instrument the library, executable and C++ unit drivers. The sandbox blocks LeakSanitizer's process inspection, so the verification uses AddressSanitizer with leak detection disabled and UndefinedBehaviorSanitizer with fail-fast reporting.

```sh
san_build=$(mktemp -d)
export SANITIZER_FLAGS='-fsanitize=address,undefined -fno-omit-frame-pointer'
export ASAN_OPTIONS=detect_leaks=0
export UBSAN_OPTIONS=halt_on_error=1

make -C nscouette_cpp -j1 BUILD_DIR="$san_build" CXX=g++ \
    CXXFLAGS="-O1 -g -Werror $SANITIZER_FLAGS" LDFLAGS="$SANITIZER_FLAGS"
sleep 20
sh nscouette_cpp/tests/check_fd.sh
sh nscouette_cpp/tests/check_units.sh "$c_build" "$san_build"
python3 nscouette_c/tests/compare_solver.py "$c_build/nsCouette" "$san_build/nsCouette"
```
