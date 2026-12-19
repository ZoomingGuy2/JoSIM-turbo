#!/usr/bin/env python3
"""Compare peak RSS and end-to-end time for stock JoSIM and JoSIM Turbo."""

import argparse
import json
import os
import shutil
import statistics
import tempfile
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
DEFAULT_CASES = [
    ("ksa4bit", "test/ex_ksa4bit.cir"),
    ("jtl_string", "test/ex_jtl_string.cir"),
    ("gen_pp_ipht", "test/ex_gen_pp_ipht.cir"),
]


def run(binary, cwd, args, cpu):
    pid = os.fork()
    if pid == 0:
        os.chdir(cwd)
        if cpu >= 0:
            try:
                os.sched_setaffinity(0, {cpu})
            except OSError:
                pass
        log = os.open("josim.log", os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644)
        os.dup2(log, 1)
        os.dup2(log, 2)
        os.execv(str(binary), [str(binary), *args])
    start = time.perf_counter()
    _, status, usage = os.wait4(pid, 0)
    elapsed = time.perf_counter() - start
    if not os.WIFEXITED(status) or os.WEXITSTATUS(status):
        raise RuntimeError(f"{binary} failed with status {status}; see {Path(cwd) / 'josim.log'}")
    return elapsed, usage.ru_maxrss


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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stock", type=Path, required=True, help="upstream JoSIM 3.1.0 josim-cli")
    parser.add_argument("--turbo", type=Path, default=REPO / "build/release-beta-local/josim-cli",
                        help="JoSIM Turbo josim-cli (default: build/release-beta-local/josim-cli)")
    parser.add_argument("--case", action="append", default=[], metavar="NAME=NETLIST",
                        help="case to measure; repeatable (default: ksa4bit, jtl_string and gen_pp_ipht)")
    parser.add_argument("--repeats", type=int, default=3, help="paired repetitions per case (default: 3)")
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
    results = {}
    for name, source in cases:
        with tempfile.TemporaryDirectory(prefix=f"josim-memory-{name}-") as directory:
            root = Path(directory)
            deck = stage(source, root / "case")
            runs = {"stock": [], "turbo": []}
            for repeat in range(args.repeats):
                order = ("stock", "turbo") if repeat % 2 == 0 else ("turbo", "stock")
                for kind in order:
                    binary = args.stock if kind == "stock" else args.turbo
                    elapsed, rss = run(binary, deck.parent,
                                       ["-m", "-V", "1", "-o", f"{name}-{kind}.csv", deck.name], args.cpu)
                    runs[kind].append({"seconds": elapsed, "rss_kb": rss})
                    print(f"{name:12s} {kind:5s} run {repeat + 1}: {elapsed:8.3f} s  {rss / 1024:8.2f} MiB",
                          flush=True)
            summary = {kind: {"seconds": statistics.median(r["seconds"] for r in values),
                              "rss_kb": statistics.median(r["rss_kb"] for r in values),
                              "runs": values} for kind, values in runs.items()}
            summary["rss_reduction_percent"] = 100 * (1 - summary["turbo"]["rss_kb"] / summary["stock"]["rss_kb"])
            summary["speedup"] = summary["stock"]["seconds"] / summary["turbo"]["seconds"]
            results[name] = summary
    print("\n| Circuit | Stock RSS | Turbo RSS | RSS reduction | Speedup |")
    print("|---|---:|---:|---:|---:|")
    for name, item in results.items():
        print(f"| {name} | {item['stock']['rss_kb'] / 1024:.2f} MiB | {item['turbo']['rss_kb'] / 1024:.2f} MiB | "
              f"{item['rss_reduction_percent']:.1f}% | {item['speedup']:.2f}× |")
    if args.json:
        args.json.write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    main()
