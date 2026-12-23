cmake_minimum_required(VERSION 3.22)
project(nsCouetteC LANGUAGES C)

option(HDF5IO "Write HDF5/XDMF snapshots" OFF)
set(NSCOUETTE_LAPACK_LIBRARIES "" CACHE STRING "Override the LP64 LAPACK/BLAS libraries")

find_package(PkgConfig REQUIRED)
pkg_check_modules(FFTW REQUIRED IMPORTED_TARGET fftw3)
if(NSCOUETTE_LAPACK_LIBRARIES)
    set(lapack ${NSCOUETTE_LAPACK_LIBRARIES})
else()
    set(BLA_SIZEOF_INTEGER 4)
    find_package(LAPACK REQUIRED)
    set(lapack LAPACK::LAPACK)
endif()

add_executable(nsCouette
    src/main.c src/checkpoint.c src/control.c src/diagnostics.c src/fd_init.c
    src/fft.c src/fields.c src/initial.c src/nonlinear.c src/params.c
    src/snapshot.c src/step.c)
set_target_properties(nsCouette PROPERTIES C_STANDARD 11 C_STANDARD_REQUIRED YES C_EXTENSIONS OFF)
target_include_directories(nsCouette PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_link_libraries(nsCouette PRIVATE PkgConfig::FFTW ${lapack} m)
if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(nsCouette PRIVATE -Wall -Wextra -Wpedantic -ffp-contract=off)
endif()

if(HDF5IO)
    find_package(HDF5 REQUIRED COMPONENTS C)
    target_compile_definitions(nsCouette PRIVATE HDF5IO)
    target_link_libraries(nsCouette PRIVATE HDF5::HDF5)
    if(HDF5_IS_PARALLEL)
        find_package(MPI REQUIRED COMPONENTS C)
        target_link_libraries(nsCouette PRIVATE MPI::MPI_C)
    endif()
endif()
