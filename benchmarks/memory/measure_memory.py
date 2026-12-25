#!/usr/bin/env python3
"""Compare end-to-end time, peak RSS and output of stock JoSIM and JoSIM Turbo."""

import argparse
import csv
import ctypes
import json
import os
import platform
import shutil
import statistics
import struct
import tempfile
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
DEFAULT_CASES = [
    ("ksa4bit", "test/ex_ksa4bit.cir"),
    ("jtl_string", "test/ex_jtl_string.cir"),
    ("gen_pp_ipht", "test/ex_gen_pp_ipht.cir"),
]


def cycle_counter(pid, cpu):
    """Count the user-mode clock cycles of a process; None where the kernel or the processor does not allow it."""
    number = {"x86_64": 298, "aarch64": 241}.get(platform.machine())
    if number is None:
        return None
    unit = 0
    for name in ("cpu_core", "cpu_atom"):  # processors with two kinds of cores have one counter unit for each
        folder = Path("/sys/bus/event_source/devices") / name
        if cpu >= 0 and folder.is_dir():
            for part in (folder / "cpus").read_text().strip().split(","):
                first, _, last = part.partition("-")
                if int(first) <= cpu <= int(last or first):
                    unit = int((folder / "type").read_text())
    flags = 1 | 1 << 1 | 1 << 5 | 1 << 6 | 1 << 12  # disabled, inherit, no kernel, no hypervisor, enable on exec
    attributes = struct.pack("=IIQQQQQQQ", 0, 64, unit << 32, 0, 0, 0, flags, 0, 0)
    counter = ctypes.CDLL(None, use_errno=True).syscall(
        ctypes.c_long(number), attributes, ctypes.c_int(pid), ctypes.c_int(-1), ctypes.c_int(-1), ctypes.c_ulong(0))
    return counter if counter >= 0 else None


def run(binary, cwd, args, cpu):
    ready, go = os.pipe()
    pid = os.fork()
    if pid == 0:
        os.close(go)
        os.chdir(cwd)
        if cpu >= 0:
            try:
                os.sched_setaffinity(0, {cpu})
            except OSError:
                pass
        log = os.open("josim.log", os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644)
        os.dup2(log, 1)
        os.dup2(log, 2)
        os.read(ready, 1)
        os.execv(str(binary), [str(binary), *args])
    os.close(ready)
    counter = cycle_counter(pid, cpu)
    start = time.perf_counter()
    os.close(go)
    _, status, usage = os.wait4(pid, 0)
    elapsed = time.perf_counter() - start
    if not os.WIFEXITED(status) or os.WEXITSTATUS(status):
        raise RuntimeError(f"{binary} failed with status {status}; see {Path(cwd) / 'josim.log'}")
    record = {"seconds": elapsed, "rss_kb": usage.ru_maxrss, "cpu_seconds": usage.ru_utime + usage.ru_stime}
    if counter is not None:
        cycles = struct.unpack("=Q", os.read(counter, 8))[0]
        os.close(counter)
        if cycles and usage.ru_utime:
            record["clock_ghz"] = cycles / usage.ru_utime / 1e9
    return record


def warm_up(cpu, duration=1.0):
    """Keep the core busy for a moment, so that the first run does not start at the low clock of an idle core."""
    pid = os.fork()
    if pid == 0:
        if cpu >= 0:
            try:
                os.sched_setaffinity(0, {cpu})
            except OSError:
                pass
        end = time.perf_counter() + duration
        while time.perf_counter() < end:
            pass
        os._exit(0)
    os.waitpid(pid, 0)


def stage(source, destination):
    source = source.resolve()
    destination.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, destination / source.name)
    for sibling in source.parent.glob("*.cir"):
        if sibling != source:
            shutil.copy2(sibling, destination / sibling.name)
    subcircuits = source.parent / "subcircuits"
    if subcircuits.is_dir():
        shutil.copytree(subcircuits, destination / "subcircuits")
    return destination / source.name


def largest_difference(first, second):
    """Largest absolute difference per unit between two CSV files, matched by column name and time."""
    if first.read_bytes() == second.read_bytes():
        return "byte-identical"
    with first.open(newline="") as a, second.open(newline="") as b:
        rows_a, rows_b = csv.reader(a), csv.reader(b)
        names_a, names_b = next(rows_a), next(rows_b)
        columns = [(name, i, names_b.index(name)) for i, name in enumerate(names_a) if i]
        worst = {}
        for row_a, row_b in zip(rows_a, rows_b, strict=True):
            if abs(float(row_a[0]) - float(row_b[0])) > 1e-18:
                raise RuntimeError(f"the time grids of {first.name} and {second.name} differ at {row_a[0]} s")
            for name, i, j in columns:
                if row_a[i] != row_b[j]:
                    unit = {"V": "V", "I": "A", "P": "rad"}[name[0].upper()]
                    worst[unit] = max(worst.get(unit, 0.0), abs(float(row_a[i]) - float(row_b[j])))
    return worst or "same values"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stock", type=Path, required=True, help="upstream JoSIM 3.1.0 josim-cli")
    parser.add_argument("--turbo", type=Path, default=REPO / "build/release-beta-local/josim-cli",
                        help="JoSIM Turbo josim-cli (default: build/release-beta-local/josim-cli)")
    parser.add_argument("--case", action="append", default=[], metavar="NAME=NETLIST",
                        help="case to measure; repeatable (default: ksa4bit, jtl_string and gen_pp_ipht)")
    parser.add_argument("--repeats", type=int, default=3, help="paired repetitions per case (default: 3)")
    parser.add_argument("--stock-repeats", type=int,
                        help="repetitions of stock JoSIM, if fewer than --repeats (0 skips it)")
    parser.add_argument("--keep", type=Path, help="copy the last output files to this directory")
    parser.add_argument("--cpu", type=int, default=0,
                        help="logical CPU for both binaries, or -1 to leave affinity unchanged (default: 0)")
    parser.add_argument("--json", type=Path, help="write the complete measurements as JSON")
    args = parser.parse_args()
    args.stock = args.stock.resolve()
    args.turbo = args.turbo.resolve()
    for binary in (args.stock, args.turbo):
        if not binary.is_file():
            parser.error(f"binary not found: {binary}")
    cases = []
    for item in args.case or [f"{name}={path}" for name, path in DEFAULT_CASES]:
        if "=" not in item:
            parser.error("--case expects NAME=NETLIST")
        name, path = item.split("=", 1)
        cases.append((name, Path(path)))
    stock_repeats = args.repeats if args.stock_repeats is None else args.stock_repeats
    results = {}
    for name, source in cases:
        with tempfile.TemporaryDirectory(prefix=f"josim-memory-{name}-") as directory:
            root = Path(directory)
            deck = stage(source, root / "case")
            runs = {"stock": [], "turbo": []}
            warm_up(args.cpu)
            for repeat in range(args.repeats):
                order = ("stock", "turbo") if repeat % 2 == 0 else ("turbo", "stock")
                for kind in order:
                    if kind == "stock" and repeat >= stock_repeats:
                        continue
                    binary = args.stock if kind == "stock" else args.turbo
                    record = run(binary, deck.parent,
                                 ["-m", "-V", "1", "-o", f"{name}-{kind}.csv", deck.name], args.cpu)
                    runs[kind].append(record)
                    clock = f"  {record['clock_ghz']:.2f} GHz" if "clock_ghz" in record else ""
                    print(f"{name:12s} {kind:5s} run {repeat + 1}: {record['seconds']:8.3f} s  "
                          f"{record['rss_kb'] / 1024:8.2f} MiB{clock}", flush=True)
            outputs = {kind: deck.parent / f"{name}-{kind}.csv" for kind in runs}
            summary = {kind: {"seconds": statistics.median(r["seconds"] for r in values),
                              "rss_kb": statistics.median(r["rss_kb"] for r in values),
                              "runs": values} for kind, values in runs.items() if values}
            if runs["stock"]:
                summary["rss_reduction_percent"] = 100 * (1 - summary["turbo"]["rss_kb"] / summary["stock"]["rss_kb"])
                summary["speedup"] = summary["stock"]["seconds"] / summary["turbo"]["seconds"]
                summary["largest_difference"] = largest_difference(outputs["stock"], outputs["turbo"])
                print(f"{name:12s} largest difference: {summary['largest_difference']}", flush=True)
            if args.keep:
                args.keep.mkdir(parents=True, exist_ok=True)
                for path in outputs.values():
                    if path.is_file():
                        shutil.copy2(path, args.keep / path.name)
            results[name] = summary
    print("\n| Circuit | Stock time | Turbo time | Speedup | Stock RSS | Turbo RSS | RSS reduction |")
    print("|---|---:|---:|---:|---:|---:|---:|")
    for name, item in results.items():
        turbo = item["turbo"]
        if "stock" not in item:
            print(f"| {name} | – | {turbo['seconds']:.3f} s | – | – | {turbo['rss_kb'] / 1024:.2f} MiB | – |")
            continue
        stock = item["stock"]
        print(f"| {name} | {stock['seconds']:.3f} s | {turbo['seconds']:.3f} s | {item['speedup']:.1f}× | "
              f"{stock['rss_kb'] / 1024:.2f} MiB | {turbo['rss_kb'] / 1024:.2f} MiB | "
              f"{item['rss_reduction_percent']:.1f}% |")
    if args.json:
        args.json.write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    main()
