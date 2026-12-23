cmake_minimum_required(VERSION 3.22)
project(nsCouetteCpp LANGUAGES C CXX)
set(CMAKE_CXX_EXTENSIONS OFF)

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

add_library(nscouette STATIC
    src/checkpoint.cpp src/control.cpp src/diagnostics.cpp src/fd_init.cpp
    src/fft.cpp src/fields.cpp src/initial.cpp src/nonlinear.cpp src/params.cpp
    src/snapshot.cpp src/solver.cpp src/step.cpp)
target_compile_features(nscouette PUBLIC cxx_std_20)
target_include_directories(nscouette PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_link_libraries(nscouette PRIVATE PkgConfig::FFTW ${lapack} m)

add_executable(nsCouette src/main.cpp)
target_link_libraries(nsCouette PRIVATE nscouette)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    foreach(target IN ITEMS nscouette nsCouette)
        target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic -ffp-contract=off)
    endforeach()
endif()

if(HDF5IO)
    find_package(HDF5 REQUIRED COMPONENTS C)
    target_compile_definitions(nscouette PRIVATE HDF5IO)
    target_link_libraries(nscouette PRIVATE HDF5::HDF5)
    if(HDF5_IS_PARALLEL)
        find_package(MPI REQUIRED COMPONENTS C)
        target_link_libraries(nscouette PRIVATE MPI::MPI_C)
    endif()
endif()
