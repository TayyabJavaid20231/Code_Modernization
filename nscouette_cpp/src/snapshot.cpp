/* SPDX-License-Identifier: GPL-3.0-or-later
 * nsCouette, translated from mod_hdf5io.f90 and mod_inOut.f90.
 * Copyright (C) 2019 Marc Avila, Bjoern Hof, Jose Manuel Lopez, Markus Rampp,
 * Liang Shi, Alberto Vela-Martin, Daniel Feldmann.
 */
#include "snapshot.h"
#include "file.h"

#ifdef HDF5IO
#include <hdf5.h>
#include <cinttypes>
#include <new>
#include <stdexcept>
#include <utility>
#include <cstring>

namespace nscouette {

template<herr_t (*Close)(hid_t)>
class HdfHandle {
public:
    explicit HdfHandle(hid_t id = -1) noexcept : id_(id) {}
    ~HdfHandle() { (void)close(); }
    HdfHandle(const HdfHandle &) = delete;
    HdfHandle &operator=(const HdfHandle &) = delete;

    [[nodiscard]] hid_t get() const noexcept { return id_; }
    [[nodiscard]] explicit operator bool() const noexcept { return id_ >= 0; }

    [[nodiscard]] herr_t close() noexcept
    {
        return id_ >= 0 ? Close(std::exchange(id_, -1)) : 0;
    }

private:
    hid_t id_;
};

static int attribute(hid_t group, const char *name, hid_t type, const void *value)
{
    HdfHandle<H5Sclose> space{H5Screate(H5S_SCALAR)};
    if (!space) return -1;
    HdfHandle<H5Aclose> attr{H5Acreate2(group, name, type, space.get(), H5P_DEFAULT, H5P_DEFAULT)};
    int status = !attr || H5Awrite(attr.get(), type, value) < 0 ? -1 : 0;
    if (attr.close() < 0) status = -1;
    if (space.close() < 0) status = -1;
    return status;
}

static int coordinates(hid_t group, const char *name, hsize_t count, const double *data)
{
    HdfHandle<H5Sclose> space{H5Screate_simple(1, &count, nullptr)};
    if (!space) return -1;
    HdfHandle<H5Dclose> set{H5Dcreate2(group, name, H5T_NATIVE_DOUBLE, space.get(), H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT)};
    int status = !set || H5Dwrite(set.get(), H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, data) < 0 ? -1 : 0;
    if (set.close() < 0) status = -1;
    if (space.close() < 0) status = -1;
    return status;
}

static int metadata(hid_t file, const struct ns_control &config, const Grid &grid,
                    size_t nx, size_t nz, int32_t step, double time, std::span<double> scratch)
{
    HdfHandle<H5Gclose> setup{H5Gcreate2(file, "setup", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT)};
    if (!setup) return -1;
    HdfHandle<H5Tclose> type{H5Tcopy(H5T_C_S1)};
    int status = 0;
    size_t git_length = strlen(nscouette_git_id);
    if (!type || H5Tset_size(type.get(), git_length ? git_length : 1) < 0 ||
        H5Tset_strpad(type.get(), H5T_STR_SPACEPAD) < 0 ||
        attribute(setup.get(), "code:git-id", type.get(), nscouette_git_id) != 0 ||
        attribute(setup.get(), "Re_i", H5T_NATIVE_DOUBLE, &config.re_i) != 0 ||
        attribute(setup.get(), "Re_o", H5T_NATIVE_DOUBLE, &config.re_o) != 0) status = -1;
    if (type.close() < 0) status = -1;
    if (setup.close() < 0) status = -1;
    if (status != 0) return status;

    HdfHandle<H5Gclose> mesh{H5Gcreate2(file, "grid", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT)};
    if (!mesh) return -1;
    if (attribute(mesh.get(), "time", H5T_NATIVE_DOUBLE, &time) != 0 ||
        attribute(mesh.get(), "step", H5T_NATIVE_INT32, &step) != 0 ||
        coordinates(mesh.get(), "r", (hsize_t)grid.n_r, grid.r.data()) != 0) status = -1;
    for (size_t i = 0; i <= nx; ++i) scratch[i] = (double)i * (grid.len_th / (double)nx);
    if (coordinates(mesh.get(), "th", nx + 1, scratch.data()) != 0) status = -1;
    for (size_t i = 0; i <= nz; ++i) scratch[i] = (double)i * (grid.len_z / (double)nz);
    if (coordinates(mesh.get(), "z", nz + 1, scratch.data()) != 0) status = -1;
    if (mesh.close() < 0) status = -1;
    return status;
}

static int write_field(hid_t root, const char *name, const hsize_t dims[3], const hsize_t plane_dims[3],
                       Fft &fft, const Fields &fields,
                       std::span<const Complex> values, std::span<Complex> spectrum,
                       std::span<double> physical, std::span<double> periodic)
{
    HdfHandle<H5Sclose> space{H5Screate_simple(3, dims, nullptr)};
    if (!space) return -1;
    HdfHandle<H5Sclose> memory{H5Screate_simple(3, plane_dims, nullptr)};
    HdfHandle<H5Dclose> set{H5Dcreate2(root, name, H5T_NATIVE_DOUBLE, space.get(), H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT)};
    int status = !memory || !set ? -1 : 0;
    size_t nx = (size_t)dims[2] - 1, nz = (size_t)dims[1] - 1;
    for (size_t r = 0; status == 0 && r < fields.nr; ++r) {
        for (size_t i = 0; i < fields.modes; ++i) spectrum[i] = values[r + i * fields.nr];
        if (fft.backward(spectrum, physical) != FftStatus::ok) {
            status = -1;
            break;
        }
        for (size_t z = 0; z <= nz; ++z) {
            const double *row = physical.data() + (z == nz ? 0 : z) * nx;
            memcpy(periodic.data() + z * (nx + 1), row, nx * sizeof(*row));
            periodic[z * (nx + 1) + nx] = row[0];
        }
        std::array<hsize_t, 3> offset{r, 0, 0};
        if (H5Sselect_hyperslab(space.get(), H5S_SELECT_SET, offset.data(), nullptr, plane_dims, nullptr) < 0 ||
            H5Dwrite(set.get(), H5T_NATIVE_DOUBLE, memory.get(), space.get(), H5P_DEFAULT, periodic.data()) < 0) status = -1;
    }
    if (set.close() < 0) status = -1;
    if (memory.close() < 0) status = -1;
    if (space.close() < 0) status = -1;
    return status;
}

static void xml_file(FILE *file, const char *path)
{
    for (const char *c = path; *c; ++c) {
        if (*c == '&') fputs("&amp;", file);
        else if (*c == '<') fputs("&lt;", file);
        else if (*c == '>') fputs("&gt;", file);
        else fputc(*c, file);
    }
}

static void data_item(FILE *file, const char *dims, const char *path, const char *dataset)
{
    fprintf(file, "<DataItem Dimensions=\"%s\" NumberType=\"Float\" Precision=\"8\" Format=\"HDF\">", dims);
    xml_file(file, path);
    fprintf(file, ":%s</DataItem>\n", dataset);
}

static int xdmf(const char *temporary, const char *path, const hsize_t dims[3], double time)
{
    File stream{fopen(temporary, "w")};
    auto *file = stream.get();
    if (!file) return -1;
    std::array<char, 64> dimensions;
    std::array<char, 24> coord;
    snprintf(dimensions.data(), dimensions.size(), "%" PRIuMAX " %" PRIuMAX " %" PRIuMAX,
             (uintmax_t)dims[0], (uintmax_t)dims[1], (uintmax_t)dims[2]);
    fprintf(file, "<?xml version=\"1.0\"?>\n<Xdmf Version=\"2.0\"><Domain>\n"
                  "<Grid Name=\"mesh\" GridType=\"Uniform\">\n"
                  "<Topology TopologyType=\"3DRectMesh\" Dimensions=\"%s\"/>\n"
                  "<Geometry GeometryType=\"VXVYVZ\">\n", dimensions.data());
    constexpr std::array axes = {"/grid/th", "/grid/z", "/grid/r"};
    for (size_t i = 0; i < 3; ++i) {
        snprintf(coord.data(), coord.size(), "%" PRIuMAX, (uintmax_t)dims[2 - i]);
        data_item(file, coord.data(), path, axes[i]);
    }
    fprintf(file, "</Geometry>\n<Time Value=\"%.17g\"/>\n", time);
    constexpr std::array names = {"u_r", "u_th", "u_z", "pressure"};
    constexpr std::array datasets = {"/fields/velocity/u_r", "/fields/velocity/u_th",
                             "/fields/velocity/u_z", "/fields/pressure"};
    for (size_t i = 0; i < 4; ++i) {
        fprintf(file, "<Attribute Name=\"%s\" AttributeType=\"Scalar\" Center=\"Node\">\n", names[i]);
        data_item(file, dimensions.data(), path, datasets[i]);
        fputs("</Attribute>\n", file);
    }
    fprintf(file, "<Attribute Name=\"velocity\" AttributeType=\"Vector\" Center=\"Node\">\n"
                  "<DataItem ItemType=\"Function\" Dimensions=\"%s 3\" Function=\"JOIN($0 , $1, $2)\">\n", dimensions.data());
    for (size_t i = 0; i < 3; ++i) data_item(file, dimensions.data(), path, datasets[i]);
    fputs("</DataItem>\n</Attribute>\n</Grid></Domain></Xdmf>\n", file);
    int status = ferror(file);
    return close_file(stream) != 0 || status ? -1 : 0;
}

int ns_snapshot_write(Fft &fft, const struct ns_control &config,
                      const Grid &grid, const Fields &fields,
                      int32_t step, double time) try
{
    std::array<char, 64> base;
    std::array<char, 72> h5;
    std::array<char, 72> xml;
    std::array<char, 80> h5_temp;
    std::array<char, 80> xml_temp;
    if (!config.fbase_ic[0] || strchr(config.fbase_ic.data(), '/') || strchr(config.fbase_ic.data(), '\\')) return -1;
    snprintf(base.data(), base.size(), "fields_%s_%08" PRId32, config.fbase_ic.data(), step);
    snprintf(h5.data(), h5.size(), "%s.h5", base.data());
    snprintf(xml.data(), xml.size(), "%s.xmf", base.data());
    snprintf(h5_temp.data(), h5_temp.size(), "%s.tmp", h5.data());
    snprintf(xml_temp.data(), xml_temp.size(), "%s.tmp", xml.data());

    const FftShape *shape = fft.shape();
    size_t nx = (size_t)shape->sample_nx, nz = (size_t)shape->sample_ny;
    if (nx + 1 > SIZE_MAX / (nz + 1) / sizeof(double)) return -1;
    std::vector<double> periodic((nx + 1) * (nz + 1));
    std::vector<double> physical(shape->sample_count);
    std::vector<Complex> spectrum(shape->spectrum_count);
    const std::array<hsize_t, 3> dims{fields.nr, nz + 1, nx + 1}, plane_dims{1, nz + 1, nx + 1};
    constexpr std::array names{"u_r", "u_th", "u_z"};
    HdfHandle<H5Fclose> file{H5Fcreate(h5_temp.data(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT)};
    int status = -1;
    if (file && metadata(file.get(), config, grid, nx, nz, step, time, periodic) == 0) {
        HdfHandle<H5Gclose> group{H5Gcreate2(file.get(), "fields", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT)};
        if (group && write_field(group.get(), "pressure", dims.data(), plane_dims.data(), fft, fields,
                                 fields.pressure, spectrum, physical, periodic) == 0) {
            HdfHandle<H5Gclose> velocity{
                H5Gcreate2(group.get(), "velocity", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT)};
            if (velocity) {
                status = 0;
                for (size_t c = 0; c < VELOCITY_COMPONENTS; ++c) {
                    if (write_field(velocity.get(), names[c], dims.data(), plane_dims.data(), fft, fields,
                                    fields.u.component[c], spectrum, physical, periodic) != 0) {
                        status = -1;
                        break;
                    }
                }
            }
            if (velocity.close() < 0) status = -1;
        }
        if (group.close() < 0) status = -1;
    }
    if (file.close() < 0) status = -1;
    if (status != 0 || xdmf(xml_temp.data(), h5.data(), dims.data(), time) != 0 ||
        rename(h5_temp.data(), h5.data()) != 0 || rename(xml_temp.data(), xml.data()) != 0) {
        remove(h5_temp.data());
        remove(xml_temp.data());
        return -1;
    }
    printf(" written hdf5/xdmf files to disk: %s.{h5,xmf}\n", base.data());
    return 0;
} catch (const std::length_error &) {
    return -1;
} catch (const std::bad_alloc &) {
    return -1;
}
} // namespace nscouette
#else
namespace nscouette {

int ns_snapshot_write(Fft &fft, const struct ns_control &config,
                      const Grid &grid, const Fields &fields,
                      int32_t step, double time)
{
    (void)fft;
    (void)config;
    (void)grid;
    (void)fields;
    (void)step;
    (void)time;
    return 0;
}
} // namespace nscouette
#endif
