/* SPDX-License-Identifier: GPL-3.0-or-later */
#include "nscouette.h"

#include <Kokkos_Core.hpp>
#include <cstdlib>

int main(int argc, char **argv)
{
    int threading = MPI_THREAD_SINGLE;
    if (MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &threading) != MPI_SUCCESS) {
        std::fputs("nsCouette could not initialize MPI\n", stderr);
        return EXIT_FAILURE;
    }
    int rank = 0;
    const int rank_status = MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    if (rank_status != MPI_SUCCESS) {
        std::fputs("nsCouette could not query its MPI rank\n", stderr);
        MPI_Abort(MPI_COMM_WORLD, rank_status);
        return EXIT_FAILURE;
    }
    int status = EXIT_FAILURE;
    try {
        Kokkos::ScopeGuard runtime(argc, argv);
        const auto result = nscouette::run(*stdin);
        if (result.status == nscouette::RunStatus::ok) status = EXIT_SUCCESS;
        else if (rank == 0) std::fprintf(stderr, "nsCouette failed to %s\n", result.failure);
    } catch (const std::exception &error) {
        std::fprintf(stderr, "nsCouette rank %d: Kokkos runtime failure: %s\n", rank, error.what());
        MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
    }
    if (MPI_Finalize() != MPI_SUCCESS) {
        std::fputs("nsCouette could not finalize MPI\n", stderr);
        return EXIT_FAILURE;
    }
    return status;
}
