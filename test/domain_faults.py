#!/usr/bin/env python3
"""Check that a test notices faults in the domain solver.

Compiles copies of single source files with one deliberate fault each, links
each of them to the test in place of the original, and runs it. The test has to
fail every time, except for the first entry, which changes nothing. Neither the
sources nor the build directory are modified.

Needs Linux and a build directory of the Makefile generator, in which the test
has been built from the present sources:

    cmake -S . -B build/dev -DCMAKE_BUILD_TYPE=Release
    cmake --build build/dev --target josim-domain-regression --parallel 4
    python3 -B test/domain_faults.py build/dev

The faults quote the code. When it changes, adapt those that are reported as
"not found", and add one for each new thing that the test should cover.
"""
import argparse
import concurrent.futures
import os
import pathlib
import re
import shlex
import subprocess
import sys
import tempfile

SOURCES = pathlib.Path(__file__).resolve().parents[1] / "src"

# What is wrong, the code, and what replaces it. The code has to occur exactly once in the file.
FAULTS = {
    "DomainRuntime.cpp": [
        ("nothing", "", ""),
        ("rest: a source that moves in this step is ignored",
         " && fedAt[k] != step;",
         ";"),
        ("rest: single steps are not compared",
         "if (quiet && repeats(g.state, l.rings.data(), l.rings.size(), l.past.data(), l.past.size(), stateBefore.get(), 0.1 * still))",
         "if (quiet)"),
        ("rest: a moving boundary is ignored",
         "settled.erase(std::remove_if(settled.begin(), settled.end(), [&](int k) { return boundary_stirs(",
         "settled.erase(std::remove_if(settled.begin(), settled.end(), [&](int k) { return false && boundary_stirs("),
        ("rest: a source at a separator is ignored",
         "for (const int u : uppersWith[signal]) { upperChanged[u] = 1; }",
         ""),
        ("rest: separators do not notice others",
         "solved[k] = upperChanged[k] || stirs(count + k, u.boundary, u.s);",
         "solved[k] = upperChanged[k];"),
        ("rest: changed separators do not tell those above",
         "if (upperChanged[k]) { for (int q = parentFirst[count + k]; q < parentFirst[count + k + 1]; ++q) { upperChanged[parent[q]] = 1; } }",
         "if (upperChanged[k]) { }"),
        ("rest: waves are not noted when a group settles",
         "if (k < plan.withLines) { note_waves(*context, groups[k].port, plan.groups[k].layout->ports, heldWaves.get() + heldAt[k]); }",
         ""),
        ("rest: the limit for waking up does not depend on the step",
         "stirring(0.1 * tolerance * std::min(1.0, (h / 0.05e-12) * (h / 0.05e-12)))",
         "stirring(tolerance)"),
        ("rest: arriving waves are ignored",
         "if (k >= plan.withLines || !repeat_waves(",
         "if (true || k >= plan.withLines || !repeat_waves("),
        ("rest: moving separators are ignored",
         "if (stirs(k, groups[k].boundary, width(k))) { wake(k); } else { ++z; }",
         "++z;"),
        ("gap: no offset current",
         "(x.ahead < 0 ? -r.shift : r.shift)",
         "0"),
        ("gap: junctions beyond their gap do not feel each other",
         "double w = from_boundary(to, x.data());",
         "double w = r == c ? from_boundary(to, x.data()) : 0;"),
        ("gap: noise keeps its amplitude",
         "current += q.share * (r.amplitude - net.noise[q.noise].amplitude) * noise_now(q.noise);",
         ""),
        ("gap: separators are not corrected",
         "for (int j = u.at; j < u.at + u.n; ++j) { X[j] += x[j] * extra[c]; }",
         ""),
        ("gap: the normal state is missed",
         "const bool normal = !(std::fabs(x.ahead) < q.normal);",
         "const bool normal = false;"),
        ("gap: no limit to the number of junctions",
         "if (crossings.size() > most) { return false; }",
         ""),
        ("noise: one step late",
         "update_noise(time);",
         "update_noise(time - h);"),
        ("noise: two devices exchange their numbers",
         "to[k] = drawn[k] / clock.scale;",
         "to[k] = drawn[k ^ 1 < count ? k ^ 1 : k] / clock.scale;"),
        ("lines: waves arrive one step early",
         "if (++ringAt[k] == w.delay) { ringAt[k] = 0; }",
         "if (++ringAt[k] >= std::max<int64_t>(1, w.delay - 1)) { ringAt[k] = 0; }"),
        ("sources: identical domains exchange theirs",
         "return p.stack ? w[4 * r + lane] : w[r];",
         "return p.stack ? w[4 * r + (lane ^ 1)] : w[r];"),
        ("steps: one that is too long is accepted",
         "{ return Ending::StepTooLarge; }",
         "{ }"),
        ("steps: those below 1 fs are accepted",
         "if (stepSize_ < 0.999e-15)",
         "if (stepSize_ < 0.999e-19)"),
        ("recording: sources one step late",
         "history->push_back(sources[k].value);",
         "history->push_back(sources[k].same ? sources[k].value : sources[k].volt2);"),
        ("recording: the last step is not worked out",
         "if (recording) { observe_shared(); record(steps - 1); }",
         "if (recording) { record(steps - 1); }"),
        ("recording: no gap correction inside of domains",
         "{ t.x[q.column] += change; }",
         "{ }"),
        ("recording: values at rest are not brought up to date",
         "if (s.watched) { observe(g, turn + 3); }",
         ""),
        ("recording: nothing is noted before a look for rest",
         "next = next || (step + 1) % checkEvery == 0;",
         ""),
    ],
    "DomainNetwork.cpp": [
        ("recording: coils in a row are not coupled among themselves",
         "{ L += static_cast<real>(M) / sigma * coilSign[k] * coilSign[other]; }",
         "{ }"),
        ("recording: the coupling to other coils is left out",
         "{ coil_current(o, coilOf[other], factor * coilSign[other] * (static_cast<real>(M) / sigma)); }",
         "{ }"),
        ("recording: parallel capacitors are added up with other roundings",
         "struct Joined { size_t first; double sum; };",
         "struct Joined { size_t first; real sum; };"),
    ],
    "DomainPlan.cpp": [
        ("recording: branches are folded in a way that shows",
         "bool folded = extra || keep, drive = false;",
         "bool folded = extra, drive = keep;"),
        ("identical domains: inductances are not compared",
         "key.append(reinterpret_cast<const char*>(&value), sizeof value);",
         ""),
        ("identical domains: connections are not compared",
         "put(end_of(p, false)); put(end_of(p, true));",
         ""),
        ("identical domains: critical currents are not compared",
         "m.k[2], m.critical, m.a",
         "m.k[2], m.a"),
        ("identical domains: phase offsets are not compared",
         "m.b, m.offset, m.subgap}) { put(x); }",
         "m.b, m.subgap}) { put(x); }"),
        ("identical domains: gaps are not compared",
         "m.b, m.offset, m.subgap}) { put(x); }",
         "m.b, m.offset}) { put(x); }"),
        ("identical domains: conductances are not compared",
         "for (const double x : {m.k[0], m.k[1], m.k[2], m.critical",
         "for (const double x : {m.critical"),
    ],
    "Matrix.cpp": [
        ("steps: too short for circuits with short lines",
         "std::round(delay / step) < 1)",
         "std::round(delay / step) < 2)"),
    ],
}


class Build:
    """How CMake compiles the library and links the test."""

    def __init__(self, directory, target):
        self.directory = directory
        flags = (directory / "CMakeFiles/josim.dir/flags.make").read_text()
        words = [re.search(rf"^{name} = ?(.*)$", flags, re.M).group(1) for name in ("CXX_DEFINES", "CXX_INCLUDES", "CXX_FLAGS")]
        compiler = re.search(r"^CMAKE_CXX_COMPILER:\w+=(.*)$", (directory / "CMakeCache.txt").read_text(), re.M).group(1)
        self.compile = [compiler, *shlex.split(" ".join(words)), "-w", f"-I{SOURCES}"]
        # The linker takes from the library only the files that it still needs.
        link = shlex.split((directory / f"test/CMakeFiles/{target}.dir/link.txt").read_text())
        link = [word for word in link if not word.startswith("-Wl,--dependency-file")]
        at = link.index("-o")
        self.link = lambda extra, output: [*link[:at], str(extra), "-o", str(output), *link[at + 2:]]


def attempt(build, arguments, limit, file, old, new):
    """Whether the test fails with the fault, and what it says."""
    text = (SOURCES / file).read_text()
    if old and text.count(old) != 1:
        return None, f"not found: the code occurs {text.count(old)} times in {file}"
    with tempfile.TemporaryDirectory(prefix="domain-fault-") as name:
        folder = pathlib.Path(name)
        (folder / file).write_text(text.replace(old, new) if old else text)
        for command, where in ((build.compile + ["-c", str(folder / file), "-o", str(folder / "fault.o")], folder),
                               (build.link(folder / "fault.o", folder / "test"), build.directory / "test")):
            made = subprocess.run(command, cwd=where, capture_output=True, text=True)
            if made.returncode:
                return None, "not built: " + made.stderr[-500:]
        try:
            done = subprocess.run([str(folder / "test"), *arguments], cwd=folder, capture_output=True, text=True, errors="replace", timeout=limit)
        except subprocess.TimeoutExpired:
            return True, "does not end"
    lines = [line.strip() for line in (done.stderr or done.stdout).splitlines() if line.strip()]
    said = (lines[-1] if done.stderr else lines[0]) if lines else ""
    return done.returncode != 0, said if done.returncode >= 0 else f"signal {-done.returncode}"


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("build", type=pathlib.Path, help="build directory")
    parser.add_argument("--test", default="josim-domain-regression", metavar="COMMAND",
                        help='target of the test, and its arguments: "josim-domain-fuzz --count 500"')
    parser.add_argument("--jobs", type=int, default=os.cpu_count(), help="faults to try at a time")
    parser.add_argument("--only", type=int, nargs="+", metavar="N", help="numbers of the faults to try")
    parser.add_argument("--limit", type=float, default=120, metavar="SECONDS", help="time for a test, after which it counts as failed")
    options = parser.parse_args()
    target, *arguments = shlex.split(options.test)
    build = Build(options.build.resolve(), target)
    faults = [(file, *fault) for file, listed in FAULTS.items() for fault in listed]
    chosen = options.only or range(len(faults))
    good = 0
    with concurrent.futures.ThreadPoolExecutor(options.jobs) as pool:
        results = pool.map(lambda k: attempt(build, arguments, options.limit, faults[k][0], *faults[k][2:]), chosen)
        for k, (failed, said) in zip(chosen, results):
            wanted = bool(faults[k][2])
            good += failed is wanted
            verdict = "NOT TRIED" if failed is None else ("caught" if wanted else "FAILS") if failed else ("NOT CAUGHT" if wanted else "passes")
            print(f"{k:2} {faults[k][1]:66} {verdict:10} {said if failed is not False else ''}".rstrip()[:240], flush=True)
    print(f"{good} of {len(chosen)} as they should be")
    return 0 if good == len(chosen) else 1


if __name__ == "__main__":
    sys.exit(main())
