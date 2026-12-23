#!/usr/bin/env python3
"""Compare the C++20 serial CLI and MPI/Kokkos CLI in isolated run directories."""
import argparse
from pathlib import Path
import math
import re
import shlex
import shutil
import struct
import subprocess
import tempfile
import time

CHECKPOINT_RECORD = struct.Struct("=10d")
DIAGNOSTICS = ("ke_mode", "ke_th", "ke_z", "ke_total", "torque")
STEP = re.compile(r"step=\s*(\d+)\s+dt=\s*(\S+)(?:\s+its=\s*(\d+))?")
largest_error = 0.0


def near(reference, actual, label, abs_tol=2e-10, rel_tol=3e-10):
    global largest_error
    if not (math.isfinite(reference) and math.isfinite(actual)):
        raise AssertionError(f"{label}: nonfinite data {reference!r}, {actual!r}")
    difference = abs(reference - actual)
    largest_error = max(largest_error, difference)
    if difference > abs_tol + rel_tol * abs(reference):
        raise AssertionError(f"{label}: {reference:.17g} vs {actual:.17g}")


def compare(reference, actual, h5diff):
    def outputs(directory, patterns):
        return sorted(path.name for pattern in patterns for path in directory.glob(pattern))

    patterns = ("coeff_test.????????", "probe*.dat", "*.h5", "*.xmf")
    assert outputs(reference, patterns) == outputs(actual, patterns)
    for name in outputs(reference, ("coeff_test.????????",)):
        a, b = (reference / name).read_bytes(), (actual / name).read_bytes()
        assert len(a) == len(b) and len(a) % CHECKPOINT_RECORD.size == 0
        for index, (left, right) in enumerate(zip(CHECKPOINT_RECORD.iter_unpack(a),
                                                  CHECKPOINT_RECORD.iter_unpack(b))):
            assert left[8:] == right[8:], (name, index, "wavenumbers")
            for c, (value, received) in enumerate(zip(left[:8], right[:8])):
                near(value, received, (name, index, c))

    for name in (*DIAGNOSTICS, *outputs(reference, ("probe*.dat",))):
        a, b = (reference / name).read_text().splitlines(), (actual / name).read_text().splitlines()
        assert len(a) == len(b), name
        for line, (left, right) in enumerate(zip(a, b)):
            if left.startswith("#"):
                assert left == right, (name, line)
                continue
            left, right = left.split(), right.split()
            assert len(left) == len(right), (name, line)
            for x, y in zip(left, right):
                near(float(x), float(y), (name, line))

    for name in ("restart", "parameters.out"):
        assert (reference / name).is_file() == (actual / name).is_file(), name
        if (reference / name).is_file():
            assert (reference / name).read_bytes() == (actual / name).read_bytes(), name

    a, b = (STEP.findall((directory / "stdout").read_text()) for directory in (reference, actual))
    assert a and len(a) == len(b)
    for (step, dt, iterations), (step_mpi, dt_mpi, iterations_mpi) in zip(a, b):
        assert (step, iterations) == (step_mpi, iterations_mpi)
        near(float(dt), float(dt_mpi), f"step {step} dt", abs_tol=1e-14)
    if h5diff:
        names = outputs(actual, ("*.h5",))
        assert names, "expected HDF5 snapshots"
        for name in names:
            subprocess.run([h5diff, "-d", "2e-9", reference / name, actual / name], check=True, timeout=30)
        for name in outputs(actual, ("*.xmf",)):
            assert (reference / name).read_bytes() == (actual / name).read_bytes(), name


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("serial", type=lambda p: str(Path(p).resolve()))
    parser.add_argument("modern", type=lambda p: str(Path(p).resolve()))
    parser.add_argument("--mpi", default="mpirun")
    parser.add_argument("--mpi-args", default="")
    parser.add_argument("--cooldown", type=float, default=5.0)
    parser.add_argument("--h5diff", help="compare HDF5 snapshots with this executable")
    parser.add_argument("--stages", nargs=2, metavar=("SERIAL_DRIVER", "MODERN_DRIVER"))
    args = parser.parse_args()
    if args.cooldown < 0:
        parser.error("--cooldown must be nonnegative")
    base = Path(__file__).with_name("perturbed.in").read_text()

    def launch(directory, input_text, ranks=None, threads=1, error=None, executable=None):
        directory.mkdir(exist_ok=True)
        cmd = [executable or args.serial] if ranks is None else [
            args.mpi, *shlex.split(args.mpi_args), "-n", str(ranks), executable or args.modern,
            f"--kokkos-num-threads={threads}",
        ]
        run = subprocess.run(cmd, input=input_text, cwd=directory, text=True,
                             capture_output=True, timeout=30, check=False)
        (directory / "stdout").write_text(run.stdout)
        if error is not None:
            assert run.returncode != 0 and error in run.stderr, (cmd, run.stdout, run.stderr)
        elif run.returncode != 0:
            raise RuntimeError(f"{cmd} failed ({run.returncode})\n{run.stdout}{run.stderr}")
        time.sleep(args.cooldown)

    with tempfile.TemporaryDirectory(prefix="nscouette-verify-") as work:
        work = Path(work)
        if args.stages:
            s, m = work / "stages-serial", work / "stages-6"
            launch(s, base, executable=str(Path(args.stages[0]).resolve()))
            launch(m, base, 6, 1, executable=str(Path(args.stages[1]).resolve()))
            reference, actual = ((p / "stdout").read_text().split() for p in (s, m))
            assert len(reference) == len(actual) and reference
            for index, (x, y) in enumerate(zip(reference, actual)):
                near(float(x), float(y), ("solver stages", index))
            print("PASS initial fields, advection, CFL, predictor and corrector stages", flush=True)
        serial, mpi = work / "fixed-serial", work / "fixed-4x2"
        launch(serial, base)
        for ranks, threads in ((1, 1), (1, 2), (4, 2), (6, 1)):
            path = work / f"fixed-{ranks}x{threads}"
            launch(path, base, ranks, threads)
            compare(serial, path, args.h5diff)
            print(f"PASS fixed step {ranks} MPI rank(s), {threads} Kokkos thread(s)", flush=True)

        adaptive = base.replace("init_dt=1e-4, variable_dt=.false.", "init_dt=1e-3, variable_dt=.true.")
        s, m = work / "adaptive-serial", work / "adaptive-6"
        launch(s, adaptive)
        launch(m, adaptive, 6)
        compare(s, m, args.h5diff)
        assert any(float(dt) != 1e-3 for _, dt, _ in STEP.findall((m / "stdout").read_text()))
        print("PASS adaptive CFL and refactorization", flush=True)

        continuation = adaptive.replace("restart=0", "restart=1")
        s, m = work / "restart-serial", work / "restart-4"
        shutil.copytree(work / "adaptive-6", s)
        shutil.copytree(work / "adaptive-serial", m)
        launch(s, continuation)
        launch(m, continuation, 4)
        compare(s, m, args.h5diff)
        changed = work / "restart-6"
        shutil.copytree(work / "fixed-4x2", changed)
        launch(changed, continuation, 6)
        reference = work / "restart-fixed-serial"
        shutil.copytree(work / "fixed-serial", reference)
        launch(reference, continuation)
        compare(reference, changed, args.h5diff)
        print("PASS cross-restarts and changed MPI rank count", flush=True)

        resized = base.replace("restart=0", "restart=2").replace("m_r=17, m_th=4", "m_r=19, m_th=5")
        s, m = work / "resize-serial", work / "resize-6"
        for old, new in ((serial, s), (mpi, m)):
            shutil.copytree(old, new)
        launch(s, resized)
        launch(m, resized, 6)
        compare(s, m, args.h5diff)
        print("PASS mode 2 radial and spectral remap", flush=True)

        s, m = work / "radial-serial", work / "radial-4"
        for directory in (s, m):
            directory.mkdir()
            (directory / "radial_distribution.in").write_text(
                "".join(f"{1 + r / 16:.17g}\n" for r in range(17)))
        radial = base.replace("alpha=0.35", "alpha=-1")
        launch(s, radial)
        launch(m, radial, 4)
        compare(s, m, args.h5diff)
        print("PASS external radial coordinates and boundary probes", flush=True)

        corrupt = work / "bad-checkpoint"
        shutil.copytree(mpi, corrupt)
        with (corrupt / "coeff_test.00000005").open("r+b") as checkpoint:
            checkpoint.truncate(80)
        launch(corrupt, continuation, 4, error="read the checkpoint")
        blocked = work / "blocked-output"
        (blocked / "ke_mode").mkdir(parents=True)
        launch(blocked, base, 4, error="open diagnostic output files")
        too_many = base.replace("m_th=4, m_z0=7", "m_th=1, m_z0=1")
        launch(work / "unsupported-ranks", too_many, 6, error="rank count exceeds")
        print(f"PASS coordinated errors; maximum compared absolute difference {largest_error:.3g}")


if __name__ == "__main__":
    main()
