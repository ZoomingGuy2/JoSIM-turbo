#!/usr/bin/env python3
"""Compare rounded and accurate transmission-line delays with WRspice."""

import argparse
import csv
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
DECK = HERE / "near_time_dense.cir"
REFERENCE = HERE / "wrspice_physical_0p9765625fs.csv"
EDGE = 3.339e-9
WINDOW = (3333e-12, 3344e-12)


def read_trace(path):
    with Path(path).open(newline="") as stream:
        reader = csv.reader(stream)
        header = next(reader)
        if len(header) < 2:
            raise RuntimeError(f"expected time and current columns in {path}")
        rows = [(float(row[0]), float(row[1])) for row in reader if row]
    if not rows:
        raise RuntimeError(f"no samples in {path}")
    return rows


def interpolate(rows, time):
    if time <= rows[0][0]:
        return rows[0][1]
    if time >= rows[-1][0]:
        return rows[-1][1]
    low, high = 0, len(rows) - 1
    while high - low > 1:
        middle = (low + high) // 2
        if rows[middle][0] <= time:
            low = middle
        else:
            high = middle
    t0, y0 = rows[low]
    t1, y1 = rows[high]
    return y0 if t1 == t0 else y0 + (y1 - y0) * (time - t0) / (t1 - t0)


def descending_crossing(rows, start=3338e-12, end=3342e-12):
    for (t0, y0), (t1, y1) in zip(rows, rows[1:]):
        if t1 < start or t0 > end:
            continue
        if y0 > 0.0 >= y1:
            return t0 + (t1 - t0) * y0 / (y0 - y1)
    return None


def run_mode(binary, extra, workspace, name):
    output = workspace / f"{name}.csv"
    command = [str(binary), "-m", *extra, "-o", str(output), str(DECK)]
    result = subprocess.run(command, capture_output=True, text=True, timeout=120)
    if result.returncode != 0:
        raise RuntimeError(
            f"{' '.join(extra) or 'default'} run failed ({result.returncode})\n"
            f"{result.stdout}{result.stderr}"
        )
    return read_trace(output), output.read_bytes()


def summarize(rows, reference):
    edge = interpolate(rows, EDGE)
    rms = (sum((y - interpolate(reference, t)) ** 2 for t, y in rows if WINDOW[0] <= t <= WINDOW[1])
           / max(1, sum(1 for t, _ in rows if WINDOW[0] <= t <= WINDOW[1]))) ** 0.5
    return {
        "edge": edge,
        "error": edge - interpolate(reference, EDGE),
        "rms": rms,
        "crossing": descending_crossing(rows),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path, help="path to josim-cli")
    parser.add_argument("--check", action="store_true", help="fail if accuracy does not improve")
    args = parser.parse_args()
    binary = args.binary.resolve()
    if not binary.is_file():
        parser.error(f"binary not found: {binary}")

    reference = read_trace(REFERENCE)
    with tempfile.TemporaryDirectory(prefix="josim-accuracy-") as directory:
        workspace = Path(directory)
        rounded_rows, _ = run_mode(binary, [], workspace, "rounded")
        accurate_rows, accurate_bytes = run_mode(binary, ["-A"], workspace, "accurate")
        for index, flags in enumerate((["--accuracy"], ["--accurate-delays"]), start=1):
            _, alias_bytes = run_mode(binary, flags, workspace, f"alias{index}")
            if alias_bytes != accurate_bytes:
                raise SystemExit(f"{' '.join(flags)} and -A produced different CSV output")

    rounded = summarize(rounded_rows, reference)
    accurate = summarize(accurate_rows, reference)
    reference_summary = summarize(reference, reference)

    print("| Mode | I(3339 ps) (µA) | Absolute error vs WRspice (µA) | RMS 3333–3344 ps (µA) | Descending crossing (ps) |")
    print("|---|---:|---:|---:|---:|")
    for label, item in (
        ("Rounded (default)", rounded),
        ("Fractional (-A / --accuracy)", accurate),
        ("WRspice physical reference", reference_summary),
    ):
        crossing = "n/a" if item["crossing"] is None else f"{item['crossing'] * 1e12:.4f}"
        print(f"| {label} | {item['edge'] * 1e6:.6f} | {abs(item['error']) * 1e6:.6f} | "
              f"{item['rms'] * 1e6:.6f} | {crossing} |")

    if args.check:
        if abs(rounded["edge"] - accurate["edge"]) < 1e-7:
            raise SystemExit("accuracy flag did not change the transmission-line result")
        # With rounded delays this circuit decides by a hair: a relative change of 1e-13 in one source moves
        # the edge by several uA with every solver, and now and then right onto the reference. So the rounded
        # run is judged by its RMS over the window, which was 0.44 uA or more in 72 runs changed like that.
        # The accurate run does not react to such changes.
        if abs(accurate["error"]) > 5e-7:
            raise SystemExit(f"unexpected error of the accurate run: {accurate['error']:.3e}")
        if accurate["rms"] >= 0.5 * rounded["rms"]:
            raise SystemExit("accuracy mode did not substantially reduce the WRspice error")


if __name__ == "__main__":
    main()
