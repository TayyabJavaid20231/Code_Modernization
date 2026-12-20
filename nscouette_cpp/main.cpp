/* SPDX-License-Identifier: GPL-3.0-or-later */
#include "nscouette.h"

#include <cstdlib>

int main()
{
    const auto result = nscouette::run(*stdin);
    if (result.status == nscouette::RunStatus::ok) return EXIT_SUCCESS;
    std::fprintf(stderr, "nsCouette failed to %s\n", result.failure);
    return EXIT_FAILURE;
}
