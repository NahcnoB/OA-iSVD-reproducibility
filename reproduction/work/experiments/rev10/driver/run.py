"""Build and run the checked OA-iSVD example on macOS without changing the archive."""
import argparse
from array import array
import csv
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
CM = HERE.parents[1]


def stage_input(source, destination, rows, initial, demo):
    if not 7 <= initial < rows:
        raise ValueError("require 7 <= initial columns < rows")
    width = 8 * rows
    columns, remainder = divmod(source.stat().st_size, width)
    if remainder or not initial < columns <= rows:
        raise ValueError("require complete snapshots and initial < columns <= rows")
    if demo:
        if columns != 1024:
            raise ValueError("unexpected vortex record size")
        start, columns = 512, 176
    else:
        start = 0
    if max(rows * columns, 4 * columns**2) > 2**31-1:
        raise ValueError("stream too large for the example's 32-bit kernel indices")
    with source.open("rb") as src, destination.open("wb") as dst:
        src.seek(start * width)
        for n in range(1, columns + 1):
            data = src.read(width)
            if len(data) != width or not all(map(math.isfinite, array("d", data))):
                raise ValueError(f"short or nonfinite snapshot {n}")
            dst.write(data)
    return columns


def build(tmp, env):
    # The R4 guard generator writes relative to its own path. Run a private copy.
    kernels = tmp / "rev4/kernels"
    kernels.mkdir(parents=True)
    shutil.copy2(CM / "rev4/kernels/guard.py", kernels)
    monitor = tmp / "rev4/monitor"
    monitor.mkdir()
    for name in ("monitor.cpp", "replay.sh", "verify.py", "prefixes.csv", "summary.csv"):
        shutil.copy2(CM / "rev4/monitor" / name, monitor)
    headers = tmp / "cross/build"
    headers.mkdir(parents=True)
    for h in (CM / "cross/build").glob("*.hpp"):
        shutil.copy2(h, headers)
    shutil.copy2(CM / "cross/perf_scope.hpp", tmp / "cross")
    subprocess.run([sys.executable, "-I", "-B", "guard.py"], cwd=kernels, env=env, check=True)
    shutil.copy2(HERE / "example.cpp", kernels / "trial.cpp")
    subprocess.run(["bash", CM / "cross/compile.sh", "-DFAIR", "-Isafe", "-o", tmp / "example"],
                   cwd=kernels, env=env, check=True)


def compare(output):
    with (CM / "rev4/monitor/prefixes.csv").open(newline="") as stream:
        ref = [r for r in csv.DictReader(stream) if r["case"] == "V1" and int(r["n"]) <= 176]
    actual = list(csv.DictReader(output.splitlines()))
    if len(ref) != 144 or len(actual) != len(ref) or sum(int(a["request"]) for a in actual) != 96:
        raise ValueError("unexpected number of steps or outputs")
    for n, (a, r) in enumerate(zip(actual, ref), 33):
        if (int(a["n"]) != n or any(a[k] != r[k] for k in ("n", "q", "request", "path", "probe", "repair", "locked"))
                or not math.isclose(float(a["kappa"]), float(r["kappa"]), rel_tol=3e-15)):
            raise ValueError(f"V1 archive mismatch at column {n}")
    print("Six nonfinite Gram tests passed. V1 matched 144 steps and 96 output probes across D, H and R.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path, help="raw little-endian binary64 snapshots")
    p.add_argument("--rows", type=int, help="values per snapshot")
    p.add_argument("--initial", type=int, help="initial columns (default 32)")
    p.add_argument("--period", type=int, help="output interval (default 4, zero for final only)")
    args = p.parse_args()
    demo = args.input is None
    if demo and any(x is not None for x in (args.rows, args.initial, args.period)):
        p.error("the archived demo has a fixed schedule, use --input for custom options")
    rows = 8192 if demo else args.rows
    initial = 32 if args.initial is None else args.initial
    period = 4 if args.period is None else args.period
    if rows is None or not 0 <= period <= 2**31-1 or sys.byteorder != "little":
        p.error("require --rows, a nonnegative 32-bit period and a little-endian host")
    source = CM.parent / "vortex/recorded/vortex_261222.bin" if demo else args.input
    with TemporaryDirectory() as scratch:
        tmp = Path(scratch)
        last = stage_input(source, tmp / "stream.bin", rows, initial, demo)
        env = dict(os.environ, TMPDIR=scratch, CLANG_MODULE_CACHE_PATH=str(tmp / "modules"),
                   OMP_NUM_THREADS="1", OMP_THREAD_LIMIT="1", VECLIB_MAXIMUM_THREADS="1",
                   HOMEBREW_NO_AUTO_UPDATE="1")
        build(tmp, env)
        run = subprocess.run([tmp / "example", str(rows), str(initial), str(last), str(-1 if demo else period)],
                             cwd=tmp, env=env, text=True, stdout=subprocess.PIPE, check=True)
        if demo:
            compare(run.stdout)
        else:
            sys.stdout.write(run.stdout)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, subprocess.CalledProcessError) as error:
        sys.exit(str(error))
