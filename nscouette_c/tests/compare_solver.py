#!/usr/bin/env python3
"""Compare the C solver and a one-process build of the original Fortran solver."""

import argparse
import ctypes
import ctypes.util
import math
import pathlib
import re
import shutil
import struct
import subprocess
import tempfile
import xml.etree.ElementTree as ET


INPUT = pathlib.Path(__file__).resolve().parents[2] / "nscouette/input_nsCouette"
TEXT_FILES = ["ke_mode", "ke_th", "ke_z", "ke_total", "torque"] + [
    f"probe{i:02}.dat" for i in range(1, 7)
]
RECORD = struct.Struct("=10d")


def input_text(**changes):
    settings = dict(m_r=13, m_th=3, m_z0=3, numsteps=3, dn_coeff=1, dn_ke=1, dn_nu=1,
                    dn_prbs=1, dn_hdf5=1, print_time_screen=1)
    settings.update(changes)
    text = INPUT.read_text()
    for key, value in settings.items():
        text, count = re.subn(rf"^{key}\s*=\s*[^!\n]+", f"{key} = {value} ", text,
                              flags=re.MULTILINE | re.IGNORECASE)
        if count != 1:
            raise ValueError(f"could not select input setting {key}")
    return text


def run(solver, directory, text, seed=None, files=None):
    if seed is None:
        directory.mkdir()
    else:
        shutil.copytree(seed, directory)
    if files:
        for name, content in files.items():
            (directory / name).write_text(content)
    with (directory / "run.log").open("w") as log:
        result = subprocess.run([solver], cwd=directory, input=text, text=True, stdout=log,
                                stderr=subprocess.STDOUT, timeout=60, check=False)
    if result.returncode:
        raise RuntimeError(f"{directory.name} exited {result.returncode}\n"
                           + (directory / "run.log").read_text())


def close(a, b, absolute, relative, description):
    if not math.isclose(a, b, abs_tol=absolute, rel_tol=relative):
        raise AssertionError(f"{description}: Fortran {a:.17g}, C {b:.17g}")


def compare_coefficients(reference, port):
    a = reference.read_bytes()
    b = port.read_bytes()
    restart = reference.with_suffix(reference.suffix + ".info").read_text()
    sizes = [int(re.search(rf"\bM_{axis}_IFILE\s*=\s*(\d+)", restart, re.IGNORECASE)[1])
             for axis in ("R", "TH", "Z")]
    expected = sizes[0] * (sizes[1] + 1) * sizes[2] * RECORD.size
    if len(b) != expected or len(a) < expected:
        raise AssertionError(f"{port.name}: C size {len(b)}, Fortran size {len(a)}, expected {expected}")
    # Fortran leaves existing file tails after overwriting with a smaller grid.
    for k, (ra, rb) in enumerate(zip(RECORD.iter_unpack(a[:expected]), RECORD.iter_unpack(b))):
        for i, (x, y) in enumerate(zip(ra, rb)):
            close(x, y, 3e-8 if i in (6, 7) else 2e-10, 3e-10,
                  f"{port.name} coefficient {k}, column {i}")


def data_rows(path):
    return [[float(v) for v in line.split()] for line in path.read_text().splitlines()
            if line.strip() and not line.startswith("#")]


def compare(reference, port, step, appended_rows):
    compare_coefficients(reference / f"coeff_DNS1.{step:08}", port / f"coeff_DNS1.{step:08}")
    for filename in TEXT_FILES:
        a = data_rows(reference / filename)
        b = data_rows(port / filename)
        if len(a) != len(b) or len(a) != appended_rows:
            raise AssertionError(f"{filename}: Fortran {len(a)} rows, C {len(b)}, expected {appended_rows}")
        for row, (arow, brow) in enumerate(zip(a, b)):
            if len(arow) != len(brow):
                raise AssertionError(f"{filename}: differing column count at row {row}")
            for x, y in zip(arow, brow):
                close(x, y, 2e-10, 3e-10, f"{filename} row {row}")


def compare_snapshot(reference, port):
    reader = ctypes.CDLL(ctypes.util.find_library("hdf5_serial_hl"))
    core = ctypes.CDLL(ctypes.util.find_library("hdf5_serial"))
    hid = ctypes.c_int64
    hsize = ctypes.c_uint64
    core.H5Fopen.argtypes = [ctypes.c_char_p, ctypes.c_uint, hid]
    core.H5Fopen.restype = hid
    core.H5Fclose.argtypes = [hid]
    reader.H5LTget_dataset_info.argtypes = [
        hid, ctypes.c_char_p, ctypes.POINTER(hsize), ctypes.c_void_p, ctypes.c_void_p,
    ]
    reader.H5LTread_dataset_double.argtypes = [hid, ctypes.c_char_p, ctypes.POINTER(ctypes.c_double)]
    reader.H5LTget_attribute_double.argtypes = [
        hid, ctypes.c_char_p, ctypes.c_char_p, ctypes.POINTER(ctypes.c_double),
    ]
    handles = [core.H5Fopen(str(path).encode(), 0, 0) for path in (reference, port)]
    try:
        if any(handle < 0 for handle in handles):
            raise AssertionError("could not open both field snapshots")
        for group, name in (("grid", "time"), ("setup", "Re_i"), ("setup", "Re_o")):
            values = [ctypes.c_double(), ctypes.c_double()]
            for handle, value in zip(handles, values):
                if reader.H5LTget_attribute_double(handle, group.encode(), name.encode(), ctypes.byref(value)) < 0:
                    raise AssertionError(f"missing attribute {group}/{name}")
            close(values[0].value, values[1].value, 1e-14, 1e-14, name)
        for name, rank in (("grid/r", 1), ("grid/th", 1), ("grid/z", 1), ("fields/pressure", 3),
                           ("fields/velocity/u_r", 3), ("fields/velocity/u_th", 3),
                           ("fields/velocity/u_z", 3)):
            dims, values = [], []
            for handle in handles:
                shape = (hsize * rank)()
                if reader.H5LTget_dataset_info(handle, name.encode(), shape, None, None) < 0:
                    raise AssertionError(f"missing dataset {name}")
                array = (ctypes.c_double * math.prod(shape))()
                if reader.H5LTread_dataset_double(handle, name.encode(), array) < 0:
                    raise AssertionError(f"could not read dataset {name}")
                dims.append(tuple(shape))
                values.append(array)
            if dims[0] != dims[1]:
                raise AssertionError(f"{name}: shapes differ {dims}")
            for i, (x, y) in enumerate(zip(*values)):
                close(x, y, 3e-8 if name == "fields/pressure" else 2e-10, 3e-10,
                      f"{name}[{i}]")
        for path in (reference, port):
            xml = ET.parse(path.with_suffix(".xmf"))
            items = xml.findall(".//DataItem[@Format='HDF']")
            if len(items) != 10 or any(not item.text.strip().startswith(path.name + ":")
                                       for item in items):
                raise AssertionError(f"{path.name}: invalid XDMF references")
    finally:
        for handle in handles:
            if handle >= 0:
                core.H5Fclose(handle)


def verify(root, reference, port, hdf5):
    def pair(case, text, seeds=(None, None), files=None):
        paths = root / f"{case}-fortran", root / f"{case}-c"
        run(reference, paths[0], text, seeds[0], files)
        run(port, paths[1], text, seeds[1], files)
        return paths

    adaptive = pair("adaptive", input_text())
    compare(*adaptive, 3, 3)
    print("PASS adaptive time steps and text diagnostics")
    fixed = pair("fixed", input_text(variable_dt="F", numsteps=2))
    compare(*fixed, 2, 2)
    print("PASS fixed time steps")

    sample = pair("sample-grid", input_text(m_r=32, m_th=16, m_z0=16, numsteps=2, dn_hdf5=1000))
    compare(*sample, 2, 2)
    print("PASS repository sample grid")

    resumed = pair("cross-restart", input_text(restart=1, numsteps=2),
                   (adaptive[1], adaptive[0]))
    compare(*resumed, 5, 5)
    print("PASS C and Fortran cross-restart and diagnostic append")

    remapped = pair("remapped", input_text(restart=2, m_r=15, m_th=4, m_z0=2, alpha="0.8", numsteps=2),
                    adaptive)
    compare(*remapped, 2, 2)
    print("PASS radial and Fourier restart remapping with reset time")

    stretched = pair("stretched", input_text(restart=1, variable_dt="F", alpha="0.6", numsteps=1),
                     adaptive)
    compare(*stretched, 4, 4)
    print("PASS same-dimension restart on a different radial distribution")

    inner = 0.868 / (1.0 - 0.868)
    radii = "".join(f"{inner + (i / 12)**1.3:.17g}\n" for i in range(13))
    custom = pair("custom-grid", input_text(alpha=-1, numsteps=1), files={"radial_distribution.in": radii})
    compare(*custom, 1, 1)
    resized = pair("custom-grid-restart", input_text(restart=2, m_r=15, numsteps=1),
                   custom, {"radial_distribution_old.in": radii})
    compare(*resized, 1, 1)
    print("PASS custom radial grid and checkpoint interpolation from a saved radial file")

    damaged = root / "truncated"
    shutil.copytree(adaptive[1], damaged)
    old_meta = (damaged / "restart").read_bytes()
    checkpoint = damaged / "coeff_DNS1.00000003"
    checkpoint.write_bytes(checkpoint.read_bytes()[:RECORD.size])
    failure = subprocess.run([port], cwd=damaged, input=input_text(restart=1), text=True,
                             capture_output=True, timeout=60, check=False)
    if failure.returncode == 0 or "read the checkpoint" not in failure.stderr or (
            damaged / "restart").read_bytes() != old_meta:
        raise AssertionError("truncated checkpoint did not fail cleanly")
    print("PASS truncated checkpoint surfaces an error and preserves restart metadata")
    if hdf5:
        for step in (1, 3):
            compare_snapshot(*(path / f"fields_DNS1_{step:08}.h5" for path in adaptive))
        print("PASS HDF5 fields, periodic boundaries, and XDMF references")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=pathlib.Path)
    parser.add_argument("port", type=pathlib.Path)
    parser.add_argument("--hdf5", action="store_true")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="nscouette-compare-") as directory:
        verify(pathlib.Path(directory), args.reference.resolve(), args.port.resolve(), args.hdf5)


if __name__ == "__main__":
    main()
