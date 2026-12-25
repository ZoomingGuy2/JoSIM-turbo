#!/usr/bin/env python3
"""Show how much a result depends on the timestep.

Runs a netlist at several timesteps and compares every run with the one at the smallest step: the largest error of any
printed voltage, current or phase, and the largest shift of any pulse. Needs nothing but Python.
"""

import argparse
import csv
import re
import shutil
import subprocess
import sys
import tempfile
import time
from array import array
from bisect import bisect_left
from pathlib import Path

SCALE = {"": 1.0, "f": 1e-15, "p": 1e-12, "n": 1e-9, "u": 1e-6, "m": 1e-3}
UNITS = {"V": "V", "I": "A", "P": "rad"}


def seconds(text):
    match = re.fullmatch(r"([-+]?[0-9]*\.?[0-9]+(?:e[-+]?[0-9]+)?)([fpnum]?)s?", text.lower())
    if not match:
        raise SystemExit(f"cannot read the time '{text}' in .tran; write it as a number, for example 0.25p")
    return float(match[1]) * SCALE[match[2]]


def program(text):
    """A program given by its path or, like josaic, by a name that the shell would find."""
    found = shutil.which(text)
    if not found:
        raise argparse.ArgumentTypeError(f"cannot run '{text}': no such program")
    return Path(found)


def split_netlist(path):
    """The netlist without its .tran line and without the commands that write files (.file, .iv), and the fields of
    .tran: step, stop, print start and print step, and DST if it is there."""
    kept, times, control = [], None, False
    for line in path.read_text(encoding="latin-1").split("\n"):  # any encoding: every byte reaches JoSIM unchanged
        word = line.split(maxsplit=1)[0].lower() if line.split() else ""
        if word in (".control", ".endc"):
            control = word == ".control"
        command = word if word.startswith(".") else "." + word if control else ""  # no dots between .control and .endc
        if command == ".tran":
            if times:
                raise SystemExit("the netlist has more than one .tran line")
            fields = line.split()[1:]
            settle = [field for field in fields if field.lower() == "dst"]
            values = [seconds(field) for field in fields if field.lower() != "dst"]
            if len(values) < 2:
                raise SystemExit(f"cannot use this line, it needs a step and a stop time: {line.strip()}")
            times = values + [0.0, values[0]][len(values) - 2:] if len(values) < 4 else values
            kept.append(None)
        elif command not in (".file", ".iv"):
            kept.append(line)
    if not times:
        raise SystemExit("the netlist has no .tran line in its main file")
    return kept, times, settle


def simulate(binary, flags, folder, lines, step, times, settle, output):
    """One run. The netlist goes in through the standard input, so nothing is written next to it."""
    tran = " ".join([".tran", f"{step:.12g}", *(f"{value:.12g}" for value in times[1:]), *settle])
    text = "\n".join(tran if line is None else line for line in lines) + "\n"
    if not re.search(r"(?im)^\s*\.end\s*$", text):
        text += ".end\n"
    start = time.perf_counter()
    result = subprocess.run([str(binary), "-m", *flags, "-V", "1", "-o", str(output), "-i"], cwd=folder,
                            input=text.encode("latin-1"), stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    elapsed = time.perf_counter() - start
    log = result.stdout.decode("utf-8", "replace")
    if result.returncode or not output.is_file():
        raise SystemExit(f"{binary} failed at a step of {step * 1e12:g} ps:\n{log[-3000:]}")
    used = re.search(r"Effective timestep \(s\):\s*(\S+)", log)
    return elapsed, float(used[1]) if used else step


def read(path):
    with path.open(newline="") as stream:
        rows = csv.reader(stream)
        names = next(rows)
        columns = [array("d") for _ in names]
        for row in rows:
            for column, value in zip(columns, row):
                column.append(float(value))
    return names, columns


def crossing(times, trace, level, k):
    """The time between samples k and k+1 at which the trace passes the level, on the cubic through four samples."""
    first = max(0, min(k - 1, len(times) - 4))
    step = times[k + 1] - times[k]
    x = [(times[first + i] - times[k]) / step for i in range(4)]
    y = [trace[first + i] - level for i in range(4)]

    def cubic(p):
        total = 0.0
        for i in range(4):
            term = y[i]
            for j in range(4):
                if j != i:
                    term *= (p - x[j]) / (x[i] - x[j])
            total += term
        return total

    low, high, below = 0.0, 1.0, cubic(0.0) < 0
    for _ in range(50):
        middle = 0.5 * (low + high)
        if (cubic(middle) < 0) == below:
            low = middle
        else:
            high = middle
    return times[k] + 0.5 * (low + high) * step


def edges(times, trace, level, clear):
    """Times at which a trace passes the level away from zero. With clear=True only those that belong to a clear pulse,
    which comes from below 0.7 of the level and goes on beyond 1.3 of it."""
    sign = 1.0 if level > 0 else -1.0
    top, found = abs(level), []
    for k in range(len(times) - 1):
        if sign * trace[k] < top <= sign * trace[k + 1]:
            if clear:
                before, after = k, k + 1
                while before > 0 and 0.7 * top <= sign * trace[before] <= 1.3 * top:
                    before -= 1
                while after < len(times) - 1 and 0.7 * top <= sign * trace[after] <= 1.3 * top:
                    after += 1
                if sign * trace[before] >= 0.7 * top or sign * trace[after] <= 1.3 * top:
                    continue
            found.append(crossing(times, trace, level, k))
    return found


def compare(run, reference, window):
    """Largest error per unit, largest pulse shift, number of pulses and of pulses without a partner within the window."""
    names, columns = run
    reference_names, reference_columns = reference
    if [name.lower() for name in names] != [name.lower() for name in reference_names]:
        raise SystemExit("the runs printed different traces")
    times, count = reference_columns[0], min(len(columns[0]), len(reference_columns[0]))
    if any(abs(a - b) > 1e-17 for a, b in zip(columns[0], times)):
        raise SystemExit("the runs printed at different times; use steps that divide the print step")
    error, peak = {}, {}
    for name, ours, theirs in zip(names[1:], columns[1:], reference_columns[1:]):
        unit = UNITS.get(name[0].upper(), "?")
        error[unit] = max(error.get(unit, 0.0), max(abs(a - b) for a, b in zip(ours, theirs)))
        peak[unit] = max(peak.get(unit, 0.0), max(map(abs, theirs)))
    shift, pulses, missing = 0.0, 0, 0
    for name, ours, theirs in zip(names[1:], columns[1:], reference_columns[1:]):
        unit = UNITS.get(name[0].upper(), "?")
        if unit == "rad":
            continue
        for level in (max(theirs) / 2, min(theirs) / 2):
            if abs(level) < 0.15 * peak[unit]:
                continue
            expected = edges(times[:count], theirs[:count], level, True)
            present = edges(times[:count], ours[:count], level, False)
            for moment in expected:
                k = bisect_left(present, moment)
                distance = min((abs(present[i] - moment) for i in (k - 1, k) if 0 <= i < len(present)), default=1.0)
                pulses += 1
                if distance > window:
                    missing += 1
                else:
                    shift = max(shift, distance)
    return error, peak, shift, pulses, missing


def show(value, unit):
    for factor, prefix in ((1.0, ""), (1e-3, "m"), (1e-6, "µ"), (1e-9, "n")):
        if value >= factor:
            return f"{value / factor:.3g} {prefix}{unit}"
    return f"{value:.0e} {unit}" if value else f"0 {unit}"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("binary", type=program, help="josaic, or the path to it")
    parser.add_argument("netlist", type=Path)
    parser.add_argument("--steps", help="timesteps in ps, separated by commas; the smallest is the reference "
                                        "(default: the step of the netlist and 1/2, 1/4, 1/8, 1/16 and 1/64 of it)")
    parser.add_argument("--stock", type=program, metavar="BINARY",
                        help="also run another program, for example the josim-cli of JoSIM, at the step of the netlist")
    parser.add_argument("-A", "--accuracy", action="store_true",
                        help="also run each step with exact line delays (-A), except the smallest")
    parser.add_argument("--window", type=float, default=3.0,
                        help="how far a pulse may move, in ps, before it counts as missing (default: 3)")
    args = parser.parse_args()
    if not args.netlist.is_file():
        parser.error(f"file not found: {args.netlist}")
    lines, times, settle = split_netlist(args.netlist)
    folder = args.netlist.resolve().parent
    steps = ([float(step) * 1e-12 for step in args.steps.split(",")] if args.steps
             else [times[0] / divisor for divisor in (1, 2, 4, 8, 16, 64)])
    steps = sorted(set(steps), reverse=True)
    if len(steps) < 2:
        parser.error("give at least two timesteps")
    runs = [("Josaic" if args.stock else "", args.binary, [], step) for step in steps]
    if args.accuracy:
        runs += [("-A", args.binary, ["-A"], step) for step in steps[:-1]]
    if args.stock:
        runs.insert(0, ("--stock", args.stock, [], times[0]))
    with tempfile.TemporaryDirectory(prefix="josim-timestep-") as directory:
        results = []
        for index, (label, binary, flags, step) in enumerate(runs):
            output = Path(directory) / f"run{index}.csv"
            elapsed, used = simulate(binary.resolve(), flags, folder, lines, step, times, settle, output)
            results.append((label, step, used, elapsed, read(output)))
            output.unlink()
            print(f"{label} {step * 1e12:g} ps: {elapsed:.2f} s", file=sys.stderr, flush=True)
    reference = next(item for item in results if item[1] == steps[-1] and item[0] not in ("-A", "--stock"))
    print("| Timestep | Run | Time | Largest error | Of peak | Largest pulse shift | Pulses | Missing |")
    print("|---:|---|---:|---:|---:|---:|---:|---:|")
    for item in results:
        label, step, used, elapsed, data = item
        note = f"{used * 1e12:g} ps" + (f" (asked for {step * 1e12:g})" if abs(used / step - 1) > 1e-6 else "")
        if item is reference:
            print(f"| {note} | {label or 'default'} | {elapsed:.2f} s | reference | | | | |")
            continue
        error, peak, shift, pulses, missing = compare(data, reference[4], args.window * 1e-12)
        largest = ", ".join(show(value, unit) for unit, value in error.items())
        share = ", ".join(f"{100 * value / peak[unit]:.2g} %" if value > 1e-9 * peak[unit] else "0 %"
                          for unit, value in error.items())
        print(f"| {note} | {label or 'default'} | {elapsed:.2f} s | {largest} | {share} | {shift * 1e15:.3g} fs | "
              f"{pulses} | {missing} |")


if __name__ == "__main__":
    main()
