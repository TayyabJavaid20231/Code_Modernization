/* SPDX-License-Identifier: GPL-3.0-or-later */
#ifndef NSCOUETTE_FILE_H
#define NSCOUETTE_FILE_H

#include <cstdio>
#include <memory>

namespace nscouette {

struct FileCloser {
    void operator()(std::FILE *file) const noexcept
    {
        // Explicit closes report errors. Destruction is fallback cleanup.
        std::fclose(file);
    }
};
using File = std::unique_ptr<std::FILE, FileCloser>;

[[nodiscard]] inline int close_file(File &file) noexcept
{
    return file ? std::fclose(file.release()) : 0;
}

} // namespace nscouette

#endif
