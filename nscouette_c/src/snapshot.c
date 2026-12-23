/* SPDX-License-Identifier: GPL-3.0-or-later
 * nsCouette, translated from mod_hdf5io.f90 and mod_inOut.f90.
 * Copyright (C) 2019 Marc Avila, Bjoern Hof, Jose Manuel Lopez, Markus Rampp,
 * Liang Shi, Alberto Vela-Martin, Daniel Feldmann.
 */
#include "snapshot.h"

#ifdef HDF5IO
#include <hdf5.h>
#include <inttypes.h>
#include <stdlib.h>
#include <string.h>

static int attribute(hid_t group, const char *name, hid_t type, const void *value)
{
    hid_t space = H5Screate(H5S_SCALAR);
    if (space < 0) return -1;
    hid_t attr = H5Acreate2(group, name, type, space, H5P_DEFAULT, H5P_DEFAULT);
    int status = attr < 0 || H5Awrite(attr, type, value) < 0 ? -1 : 0;
    if (attr >= 0 && H5Aclose(attr) < 0) status = -1;
    if (H5Sclose(space) < 0) status = -1;
    return status;
}

static int coordinates(hid_t group, const char *name, hsize_t count, const double *data)
{
    hid_t space = H5Screate_simple(1, &count, NULL);
    if (space < 0) return -1;
    hid_t set = H5Dcreate2(group, name, H5T_NATIVE_DOUBLE, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    int status = set < 0 || H5Dwrite(set, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, data) < 0 ? -1 : 0;
    if (set >= 0 && H5Dclose(set) < 0) status = -1;
    if (H5Sclose(space) < 0) status = -1;
    return status;
}

static int metadata(hid_t file, const struct ns_control *config, const struct nscouette_grid *grid,
                    size_t nx, size_t nz, int32_t step, double time, double *scratch)
{
    hid_t setup = H5Gcreate2(file, "setup", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (setup < 0) return -1;
    hid_t type = H5Tcopy(H5T_C_S1);
    int status = 0;
    size_t git_length = strlen(nscouette_git_id);
    if (type < 0 || H5Tset_size(type, git_length ? git_length : 1) < 0 ||
        H5Tset_strpad(type, H5T_STR_SPACEPAD) < 0 ||
        attribute(setup, "code:git-id", type, nscouette_git_id) != 0 ||
        attribute(setup, "Re_i", H5T_NATIVE_DOUBLE, &config->re_i) != 0 ||
        attribute(setup, "Re_o", H5T_NATIVE_DOUBLE, &config->re_o) != 0) status = -1;
    if (type >= 0 && H5Tclose(type) < 0) status = -1;
    if (H5Gclose(setup) < 0) status = -1;
    if (status != 0) return status;

    hid_t mesh = H5Gcreate2(file, "grid", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (mesh < 0) return -1;
    if (attribute(mesh, "time", H5T_NATIVE_DOUBLE, &time) != 0 ||
        attribute(mesh, "step", H5T_NATIVE_INT32, &step) != 0 ||
        coordinates(mesh, "r", (hsize_t)grid->n_r, grid->r) != 0) status = -1;
    for (size_t i = 0; i <= nx; ++i) scratch[i] = (double)i * (grid->len_th / (double)nx);
    if (coordinates(mesh, "th", nx + 1, scratch) != 0) status = -1;
    for (size_t i = 0; i <= nz; ++i) scratch[i] = (double)i * (grid->len_z / (double)nz);
    if (coordinates(mesh, "z", nz + 1, scratch) != 0) status = -1;
    if (H5Gclose(mesh) < 0) status = -1;
    return status;
}

static int write_field(hid_t root, const char *name, const hsize_t dims[3], const hsize_t plane_dims[3],
                       struct nscouette_fft *fft, const struct ns_fields *fields,
                       const double complex *values, double complex *spectrum,
                       double *physical, double *periodic)
{
    hid_t space = H5Screate_simple(3, dims, NULL);
    if (space < 0) return -1;
    hid_t memory = H5Screate_simple(3, plane_dims, NULL);
    hid_t set = H5Dcreate2(root, name, H5T_NATIVE_DOUBLE, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    int status = memory < 0 || set < 0 ? -1 : 0;
    size_t nx = (size_t)dims[2] - 1, nz = (size_t)dims[1] - 1;
    for (size_t r = 0; status == 0 && r < fields->nr; ++r) {
        for (size_t i = 0; i < fields->modes; ++i) spectrum[i] = values[r + i * fields->nr];
        if (nscouette_fft_backward(fft, spectrum, physical) != FFT_OK) {
            status = -1;
            break;
        }
        for (size_t z = 0; z <= nz; ++z) {
            const double *row = physical + (z == nz ? 0 : z) * nx;
            memcpy(periodic + z * (nx + 1), row, nx * sizeof(*row));
            periodic[z * (nx + 1) + nx] = row[0];
        }
        hsize_t offset[] = {r, 0, 0};
        if (H5Sselect_hyperslab(space, H5S_SELECT_SET, offset, NULL, plane_dims, NULL) < 0 ||
            H5Dwrite(set, H5T_NATIVE_DOUBLE, memory, space, H5P_DEFAULT, periodic) < 0) status = -1;
    }
    if (set >= 0 && H5Dclose(set) < 0) status = -1;
    if (memory >= 0 && H5Sclose(memory) < 0) status = -1;
    if (H5Sclose(space) < 0) status = -1;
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
    FILE *file = fopen(temporary, "w");
    if (!file) return -1;
    char dimensions[64], coord[24];
    snprintf(dimensions, sizeof(dimensions), "%" PRIuMAX " %" PRIuMAX " %" PRIuMAX,
             (uintmax_t)dims[0], (uintmax_t)dims[1], (uintmax_t)dims[2]);
    fprintf(file, "<?xml version=\"1.0\"?>\n<Xdmf Version=\"2.0\"><Domain>\n"
                  "<Grid Name=\"mesh\" GridType=\"Uniform\">\n"
                  "<Topology TopologyType=\"3DRectMesh\" Dimensions=\"%s\"/>\n"
                  "<Geometry GeometryType=\"VXVYVZ\">\n", dimensions);
    const char *axes[] = {"/grid/th", "/grid/z", "/grid/r"};
    for (size_t i = 0; i < 3; ++i) {
        snprintf(coord, sizeof(coord), "%" PRIuMAX, (uintmax_t)dims[2 - i]);
        data_item(file, coord, path, axes[i]);
    }
    fprintf(file, "</Geometry>\n<Time Value=\"%.17g\"/>\n", time);
    const char *names[] = {"u_r", "u_th", "u_z", "pressure"};
    const char *datasets[] = {"/fields/velocity/u_r", "/fields/velocity/u_th",
                             "/fields/velocity/u_z", "/fields/pressure"};
    for (size_t i = 0; i < 4; ++i) {
        fprintf(file, "<Attribute Name=\"%s\" AttributeType=\"Scalar\" Center=\"Node\">\n", names[i]);
        data_item(file, dimensions, path, datasets[i]);
        fputs("</Attribute>\n", file);
    }
    fprintf(file, "<Attribute Name=\"velocity\" AttributeType=\"Vector\" Center=\"Node\">\n"
                  "<DataItem ItemType=\"Function\" Dimensions=\"%s 3\" Function=\"JOIN($0 , $1, $2)\">\n", dimensions);
    for (size_t i = 0; i < 3; ++i) data_item(file, dimensions, path, datasets[i]);
    fputs("</DataItem>\n</Attribute>\n</Grid></Domain></Xdmf>\n", file);
    int status = ferror(file);
    return fclose(file) != 0 || status ? -1 : 0;
}

int ns_snapshot_write(struct nscouette_fft *fft, const struct ns_control *config,
                      const struct nscouette_grid *grid, const struct ns_fields *fields,
                      int32_t step, double time)
{
    char base[64], h5[72], xml[72], h5_temp[80], xml_temp[80];
    if (!config->fbase_ic[0] || strchr(config->fbase_ic, '/') || strchr(config->fbase_ic, '\\')) return -1;
    snprintf(base, sizeof(base), "fields_%s_%08" PRId32, config->fbase_ic, step);
    snprintf(h5, sizeof(h5), "%s.h5", base);
    snprintf(xml, sizeof(xml), "%s.xmf", base);
    snprintf(h5_temp, sizeof(h5_temp), "%s.tmp", h5);
    snprintf(xml_temp, sizeof(xml_temp), "%s.tmp", xml);

    const struct nscouette_fft_shape *shape = nscouette_fft_get_shape(fft);
    size_t nx = (size_t)shape->sample_nx, nz = (size_t)shape->sample_ny;
    if (nx + 1 > SIZE_MAX / (nz + 1) / sizeof(double)) return -1;
    double *periodic = malloc((nx + 1) * (nz + 1) * sizeof(*periodic));
    double *physical = malloc(shape->sample_count * sizeof(*physical));
    double complex *spectrum = malloc(shape->spectrum_count * sizeof(*spectrum));
    const hsize_t dims[] = {fields->nr, nz + 1, nx + 1}, plane_dims[] = {1, nz + 1, nx + 1};
    hid_t file = -1, group = -1, velocity = -1;
    int status = -1;
    if (!periodic || !physical || !spectrum) goto done;
    file = H5Fcreate(h5_temp, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    if (file < 0 || metadata(file, config, grid, nx, nz, step, time, periodic) != 0) goto done;
    group = H5Gcreate2(file, "fields", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (group < 0 || write_field(group, "pressure", dims, plane_dims, fft, fields,
                                 fields->pressure, spectrum, physical, periodic) != 0) goto done;
    velocity = H5Gcreate2(group, "velocity", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (velocity < 0) goto done;
    const char *names[] = {"u_r", "u_th", "u_z"};
    for (size_t c = 0; c < VELOCITY_COMPONENTS; ++c) {
        if (write_field(velocity, names[c], dims, plane_dims, fft, fields,
                        fields->u.component[c], spectrum, physical, periodic) != 0) goto done;
    }
    status = 0;
done:
    if (velocity >= 0 && H5Gclose(velocity) < 0) status = -1;
    if (group >= 0 && H5Gclose(group) < 0) status = -1;
    if (file >= 0 && H5Fclose(file) < 0) status = -1;
    free(spectrum);
    free(physical);
    free(periodic);
    if (status != 0 || xdmf(xml_temp, h5, dims, time) != 0 ||
        rename(h5_temp, h5) != 0 || rename(xml_temp, xml) != 0) {
        remove(h5_temp);
        remove(xml_temp);
        return -1;
    }
    printf(" written hdf5/xdmf files to disk: %s.{h5,xmf}\n", base);
    return 0;
}
#else
int ns_snapshot_write(struct nscouette_fft *fft, const struct ns_control *config,
                      const struct nscouette_grid *grid, const struct ns_fields *fields,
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
#endif
