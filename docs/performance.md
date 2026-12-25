# Runtime and memory

In phase mode the CLI keeps only the internal samples that the output file needs,
so a larger print interval reduces the memory of the run as well as the size of
the file. All internal samples of the requested traces are kept in voltage mode, by
the general simulation path when the circuit has transmission lines, and for
library callers unless they set `SimulationOptions::outputSamplesOnly`.

If `N` samples are kept, the double arrays need roughly

\[
M=8N(1+U+S)\ \text{bytes},\qquad N\le\lfloor TSTOP/h\rfloor,
\]

where `U` is the number of retained matrix-unknown histories and `S` the number
of requested applied-current-source histories. The extra history is time.
A difference trace may require two histories; repeated requests may share one.
With no explicit trace selection, JoSIM retains all matrix unknowns.

For example, 5.1 million samples with one retained unknown need about 81.6 MB
for that unknown and time. Solver state, waveform data and output conversion
need additional memory.

Choose the run duration and requested traces with this storage in mind. A
timestep restart halves the step and increases the sample count. Use `-V 1`
to see the final internal step and number of samples. A smaller timestep should
be chosen to resolve the circuit dynamics, not compensated for by output
sampling alone.

JoSIM reserves storage for the kept samples in advance and avoids storing
unrequested histories. Allocation failures produce an error with the requested
size. An operating-system out-of-memory termination cannot be caught by JoSIM.

Peak memory is not just the transient working set. The CLI releases cold
parse-time layout before matrix construction, releases the retry-only expanded
netlist, model table and node aliases during the transient (and reparses the
original input only if a timestep retry needs them), releases generic devices
and setup metadata once block state has copied them, and drops solver state
before formatting. During output conversion, each requested matrix and
source-current history is reference-counted and freed after the last trace that
uses it. Result histories use pointer-sized slots rather than inline optionals.
This prevents all input histories and all output traces from being live at the
same time. Library callers keep the default history-retention behavior unless
they opt into the `Output(..., true)`/`write_output(..., true)` overloads.
These changes preserve double arithmetic and output values; there is no lossy
compression. See [Memory wins](https://github.com/ZoomingGuy2/JoSIM-turbo/blob/master/README.md#memory-wins)
and [benchmarks/memory](https://github.com/ZoomingGuy2/JoSIM-turbo/blob/master/benchmarks/memory/README.md)
for the measurements and the full list of storage tricks.

Nonlinear inductors require additional sparse solves and numerical
factorizations during Newton correction. The cost depends on current excursion,
timestep and matrix sparsity. Source samples and full waveform histories are
not duplicated for each iteration. Constant-L circuits keep the single-solve
path, including when `ALPHA=0` is written explicitly.


## Domain solver

The CLI solves phase-mode circuits with a domain solver by default. Before the run
starts it

1. reduces the network to the branches with a memory (junctions, capacitors,
   resistors and lines) and the inductors between them, in extended precision;
2. cuts it into small domains, with a tree of separators between them;
3. solves the linear equations of each domain in advance. The result is a pair of
   small dense matrices per domain: its phases as a function of the currents of
   its branches and of the phases at its boundary.

It prepares four such divisions with domains of different size and takes the one
with the lowest estimated cost per step.

A step then evaluates the branches, multiplies, and solves the equations between
the domains, which are a few levels of small dense blocks. Nearly all of this runs
in packets of four doubles. Identical domains, such as the cells of a repeated
subcircuit, share their matrices and are processed four at a time. A group of
domains whose phases repeat to within 10⁻¹² radians is skipped until something at
its boundary, or a source, moves again.

| Circuit | Steps | 0.0.4 | Now | Speedup | Peak memory, 0.0.4 → now |
|---|---:|---:|---:|---:|---:|
| 2,657-junction testbench with thermal noise and 154 lines | 9,088,000 | 2,479 s | 153 s | 16.2× | 6,563 → 584 MB |
| 112-junction testbench with thermal noise | 2,640,000 | 26.0 s | 1.87 s | 13.9× | 218 → 32 MB |
| JTL string | 8,000 | 0.36 s | 0.06 s | 5.9× | |
| 32-bit AQFP KSA, first 500 ps | 16,013 | 10.4 s | 2.46 s | 4.2× | 149 → 172 MB |
| gen_pp_ipht | 4,000 | 0.54 s | 0.15 s | 3.5× | |
| 5,672-junction MAC MCM | 24,000 | 4.58 s | 1.57 s | 2.9× | 67 → 90 MB |
| 4-bit Kogge–Stone adder | 4,000 | 0.24 s | 0.10 s | 2.3× | |
| 8-bit PCL Kogge–Stone adder | 658,100 | 13.0 s | 5.93 s | 2.2× | 103 → 98 MB |
| 1,060-junction MUX testbench | 23,450 | 0.44 s | 0.22 s | 2.0× | |

These are whole runs, including parsing and CSV output, on one performance core of
an i9-12900K. Eight copies of the first circuit side by side, one per core, take 3%
longer than a single one; with 0.0.4 it is 22%. Short runs gain less because parsing
takes a growing share. Square meshes of 576 to 10,000 junctions, which have no small
separators, gained between nothing and 1.7×.

The domain solver covers junctions with a single-harmonic current–phase relation,
linear inductors with any mutual coupling, resistors, capacitors, lossless lines,
independent sources and thermal noise. It needs a CPU with AVX2 and FMA, a timestep
of at least 1 fs, and explicit traces. Controlled or random sources, nonlinear
inductors, capacitors with `IC=`, gate-controlled and temperature-dependent
junctions, critical-current noise and voltage mode use the solvers described below.
With `-A`/`--accuracy` so do circuits with a line whose delay is not a multiple of
the timestep, and in any mode a run in which more than 200 junctions are beyond
their gap voltage at once. `-V 1` reports the number of domains, the share of them
that was awake, or the reason why the solver was not used. `-b`/`--blocks` turns it
off. It runs on one thread; use one process per core for sweeps.

## Block solver

With `-b`/`--blocks`, and for circuits that the domain solver does not cover,
eligible deterministic phase-mode circuits use a direct reduced layout and
independent block execution. The CLI defaults to one worker (`--threads N`
requests additional workers). Device kernels assemble directly in
worker-local solver buffers. Each worker advances complete startup/transient
loops, with no per-timestep thread barrier. Any requested timestep reduction
restarts all blocks on the same finer grid. The CLI’s `-V 1` reports whether this
path was selected and the block/worker counts. See [runtime options](API.md#runtime-optimizations-in-this-checkout)
for eligibility and single-worker controls.

Worker-local waveform descriptions/cursors and solver buffers add storage
proportional to circuit size. Full source waveforms are not precomputed or
retained unless requested as output traces. The history estimate above remains
applicable to the direct runtime.


The nodal runtime removes eligible auxiliary equations, including linear
capacitor branch currents, currents in small mutually coupled inductor groups
when the coupled-inductor reduction is active (automatic by default and
forceable with `-c`), grounded zero-ohm resistor constraints, and lossless
transmission-line port currents. It also
eliminates low-degree node phases and reconstructs live
phases after the solve. At runtime, lossless-line waves and voltage-source
phase histories advance locally from solved node phases. On
reduced blocks junction voltages are derived from phase history; blocks that
solve the full system keep the solved junction-voltage state for
stock-matching accuracy. Those auxiliary variables are therefore not
reconstructed on ordinary reduced steps.
Normal runs compile affine maps only for requested variables; full-state
residual checks replay the recorded eliminations numerically. Deterministic
parallel capacitors with identical
terminals are merged before component construction when their labels are not
requested. On each worker, lines with the same delay store outgoing
waves together for each timestep in a bounded buffer. When traces are specified,
the CLI stores the requested histories. Library callers retain the line-port
histories by default and can
set `SimulationOptions::retainLineHistories` to false. Grounded input phases are
prescribed directly. A scaled sparse LDLᵀ
solver handles eligible symmetric systems. KLU remains available for unsupported
or numerically unsuitable blocks. See [runtime options](API.md#runtime-optimizations-in-this-checkout).

The solver groups independent sparse rows into AVX2 lanes on supported x86
systems. For long, narrow nodal graphs, it finds small separators from the
matrix connectivity and eliminates the independent interiors before their shared
boundaries. The solver keeps the usual AMD order within each section and retries
with the ordinary ordering if the separator plan fails or cannot pack enough
rows. The separator search uses the largest connected component and leaves
small independent components behind it. Both scalar and SIMD solves combine RHS
projection and diagonal scaling
in solver order. Padded groups pack uneven independent rows, and compact
transform packets drive unrolled AVX2 projection and reconstruction. The
phase-mode runtime also batches junction, shunt, capacitor and voltage-source
updates; steady-state packets omit histories used only for final diagnostics
and flush them during the final steps. It reuses settled bias stamps and shares
phase histories with eligible shunts. Reconstructed outputs are certified by
checking the values that were produced rather than rescanning the complete RHS.
CSV and DAT output use
buffered scientific notation where the C++ library supports it.

The default build links jemalloc when available. The CLI and worker configure
a 50 ms dirty-page decay and zero muzzy decay, keeping allocation throughput
while returning freed pages promptly instead of retaining them. Configure with
`-DJOSIM_USE_JEMALLOC=OFF` for the system allocator. Allocation behavior only
changes peak memory; numerical results are unchanged. Input parsing normalizes
whitespace without per-line regular-expression passes, scans `CUS(...)` paths
directly, parses bare numeric literals without the general parameter lookup or
RPN path, constructs components in place, and reserves exact capacity for the
expanded device lists, node/label maps, and compressed matrix storage. Nodal
and affine-expression plans use flat sorted sparse storage.

## Measured results

The baseline is the official Linux x86-64 binary from the
[JoSIM 3.1.0 release](https://github.com/JoeyDelp/JoSIM/releases/tag/v3.1.0).
The tables in this document and the README are the 0.0.3 reference-suite
measurements; the [0.0.4 release notes](releases/v0.0.4.md) report paired 0.0.4
improvements against that release.
The [runtime table](https://github.com/ZoomingGuy2/JoSIM-turbo/blob/master/README.md#benchmarks) and the table below use
medians of repeated paired end-to-end runs pinned to logical CPU 0 of an Intel
Core i9-12900K, with one Turbo worker. Stock and Turbo ran the same deck,
requested timestep and output grid, and their run order alternated between
repetitions to reduce drift. Timings include startup, parsing, transient
simulation and CSV writing. The 8-bit KSA stock baseline is one archived run;
the full-AQFP stock baseline is one archived run; the other rows use three
paired runs. The memory and runtime tables use the same final Turbo build:
GCC 16.2.1 in Release mode, jemalloc with a 50 ms dirty-page decay, no PGO, and
`-ffp-contract=off`. These measurements use the default rounded
transmission-line delays.

Maximum absolute error is the largest difference across saved trace samples
matched by timestamp and trace name; voltage and current are compared where both
appear. `byte-identical` means the complete CSV file has the same SHA-256 digest.

| Circuit | Technology | Effective timestep | CSV rows | Original JoSIM 3.1.0 | JoSIM Turbo | Speedup | Max absolute error |
|---|---|---:|---:|---:|---:|---:|---:|
| 1,060-junction MUX testbench | PCL | 0.1 ps | 23,450 | 7.005 s | 0.445 s | 15.74× | byte-identical |
| 8-bit PCL Kogge–Stone adder | PCL | 0.02 ps | 131,620 | 195.201 s | 13.179 s | 14.81× | 1 × 10⁻¹⁰ V |
| 4-bit Kogge–Stone adder | RSFQ | 0.25 ps | 4,000 | 2.610 s | 0.286 s | 9.12× | 1 × 10⁻¹² V |
| JTL string | RSFQ-style | 0.25 ps | 8,000 | 4.700 s | 0.444 s | 10.58× | 1 × 10⁻¹⁶ V |
| gen_pp_ipht | RSFQ-style | 0.25 ps | 4,000 | 5.762 s | 0.627 s | 9.18× | 1 × 10⁻¹² V |
| 5,672-junction MAC MCM | RSFQ | 0.25 ps | 24,000 | 58.438 s | 5.443 s | 10.74× | 1 × 10⁻¹³ V |
| 32-bit AQFP KSA, 3.587 ns (reduced) | AQFP | 0.03125 ps | 3,588 | 723.883 s | 77.911 s | 9.29× | 3.70 × 10⁻⁶ A |

The MUX timing deck prints power traces; its complete output is byte-identical.
The separate MUX voltage-source validation deck has a maximum error of
1 × 10⁻¹⁶ V. The 8-bit KSA row uses the voltage-output validation deck; its
stock baseline is one archived run and Turbo is the median of three current
runs. The full 3.587 ns AQFP deck is reduced by default and printed on a 1 ps
grid to produce 3,588 CSV rows from 114,796 internal samples; its stock baseline
is one archived run and Turbo is the median of three current runs. The full
reduced path has a maximum current error of 3.70 × 10⁻⁶ A.
The optional fractional line-delay comparison is described in
[Accuracy](https://github.com/ZoomingGuy2/JoSIM-turbo/blob/master/README.md#accuracy) and the
[accuracy benchmark](https://github.com/ZoomingGuy2/JoSIM-turbo/blob/master/benchmarks/accuracy/README.md).

The official `JoSIM-v3.1.0-linux-x64-rhel6.tar.gz` archive was verified against
its published SHA-256. Its executable has SHA-256
`62b3c43fbea1ebb57e3685f52f0124e6d0f7b35901dac1a7a5c3efa2a622a6f8`.
Turbo retained 7,802 of 65,515 solver unknowns on MAC MCM with one symmetric
solve block and zero fallbacks. Merging 3,387 duplicate parallel capacitors
reduced the expanded capacitor count from 7,004 to 3,617.

The 4-bit Kogge–Stone adder deck contains 241 `T` transmission-line elements.
Turbo reduced the system from 24,410 to 2,159 unknowns with one symmetric solve
block, 2,092 SIMD junction updates per step, and zero solver fallbacks. The JTL
string retained 2,005 of 24,070 unknowns, gen_pp_ipht retained 3,782 of 46,384,
and the MUX testbench retained 1,028 of 12,278 unknowns in four condensed
blocks. The full AQFP reduced path retained 40,565 of 111,769 unknowns with
8,908 SIMD junction updates.

### Memory benchmark

End-to-end peak RSS on the same host, measured with the stock JoSIM 3.1.0
binary and the default system-allocator Turbo build (`-m -V 1`, one worker)
pinned to one logical CPU. Rows are medians of three paired runs, except the
8-bit KSA stock row (one archived voltage-deck run) and the full-AQFP stock
row (one archived run, because stock peaks near 26 GiB). The full records and harness are in
[benchmarks/memory](https://github.com/ZoomingGuy2/JoSIM-turbo/blob/master/benchmarks/memory/README.md).

| Circuit | Stock RSS | Turbo RSS | RSS reduction | End-to-end speedup | Accuracy vs stock |
|---|---:|---:|---:|---:|---|
| 1,060-junction MUX testbench | 36.68 MiB | 23.97 MiB | 34.6% | 15.74× | byte-identical |
| 8-bit PCL Kogge–Stone adder | 140.86 MiB | 103.64 MiB | 26.4% | 14.81× | 1 × 10⁻¹⁰ V |
| 4-bit Kogge–Stone adder | 65.05 MiB | 29.98 MiB | 53.9% | 9.12× | 1 × 10⁻¹² V |
| JTL string | 47.42 MiB | 30.60 MiB | 35.5% | 10.58× | 1 × 10⁻¹⁶ V |
| gen_pp_ipht | 86.81 MiB | 46.89 MiB | 46.0% | 9.18× | 1 × 10⁻¹² V |
| 5,672-junction MAC MCM | 139.27 MiB | 68.12 MiB | 51.1% | 10.74× | 1 × 10⁻¹³ V |
| 32-bit AQFP KSA, 3.587 ns (reduced)* | 26,546.96 MiB | 253.77 MiB | 99.0% | 9.29× | 3.70 × 10⁻⁶ A |

\* The huge full-AQFP reduction is dominated by stock JoSIM retaining
unrequested internal histories for all 7,517 ideal transmission lines; stock
keeps roughly 30,000 line histories at 114,796 samples, or about 26 GiB. The CLI
block runtime keeps only requested traces and bounded delay buffers, so this is
primarily stock JoSIM's unoptimized handling of ideal transmission lines, not
the new compact component-storage changes. The full 3.587 ns AQFP stock run
took 723.883 s and peaked at 27,184,084 KiB; Turbo used the default reduced path
and took 77.911 s (median of three). Its maximum current error on this deck is
3.70 × 10⁻⁶ A. These figures predate the domain solver, and at that time the
transient still kept its complete internal history. The output and
cold-state releases above reduce peak around and after the solve. The memory
tricks are detailed in the
[README memory section](https://github.com/ZoomingGuy2/JoSIM-turbo/blob/master/README.md#memory-wins).

### Standalone example benchmarks

The three standalone examples directly under `test/` are the corresponding rows
of the paired table above. Their end-to-end timings (including startup and
output) are repeated here for convenience.

| Netlist | JoSIM 3.1.0 (ms) | JoSIM Turbo (ms) | Speedup | Max absolute error |
|---|---:|---:|---:|---:|
| [ex_gen_pp_ipht.cir](https://github.com/ZoomingGuy2/JoSIM-turbo/blob/master/test/ex_gen_pp_ipht.cir) | 5,762.0 | 627.0 | 9.18× | 1 × 10⁻¹² V |
| [ex_jtl_string.cir](https://github.com/ZoomingGuy2/JoSIM-turbo/blob/master/test/ex_jtl_string.cir) | 4,700.0 | 444.0 | 10.58× | 1 × 10⁻¹⁶ V |
| [ex_ksa4bit.cir](https://github.com/ZoomingGuy2/JoSIM-turbo/blob/master/test/ex_ksa4bit.cir) | 2,610.0 | 286.0 | 9.12× | 1 × 10⁻¹² V |

[`ex_jtl_basic.cir`](https://github.com/ZoomingGuy2/JoSIM-turbo/blob/master/test/ex_jtl_basic.cir) includes a 480-point model I–V
sweep before its two-junction transient. To time only the transient, remove the
`.IV` directive from a scratch copy.

### Accuracy benchmark

Lossless-line delays are rounded to the nearest internal timestep by default.
The optional `-A`/`--accuracy` flag keeps fractional delays, using accepted
history interpolation and implicit current-sample coupling for sub-step
delays. The
[AQFP Sum 11 four-junction benchmark](https://github.com/ZoomingGuy2/JoSIM-turbo/blob/master/benchmarks/accuracy/README.md)
is a small extraction from the larger AQFP Sum 11 run that preserves the point
with the largest line-rounding error observed in the full simulation. On this
testbench, enabling the flag reduced the 3339 ps current error against the
WRspice physical-delay reference from 1.626582 µA to 0.183397 µA. It is
intentionally off by default; see
[Accuracy](https://github.com/ZoomingGuy2/JoSIM-turbo/blob/master/README.md#accuracy)
for the comparison table and the benchmark runner.

The rounded result of this testbench depends on rounding errors and therefore on
the solver and the platform's math library; the numbers above are those of 0.0.4.
The fractional result remains stable.

## Reproducing a comparison

Run both binaries on the same netlist with the same requested transient and
print settings, and pin each run to the same core. For example, the public
[4-bit Kogge–Stone adder](https://github.com/ZoomingGuy2/JoSIM-turbo/blob/master/test/ex_ksa4bit.cir) can be run as follows using
absolute paths to the binaries:

```sh
taskset -c 0 "$ORIGINAL_JOSIM" -m -V 1 -o original.csv test/ex_ksa4bit.cir
taskset -c 0 "$JOSIM_TURBO" -m -V 1 -o turbo.csv test/ex_ksa4bit.cir
```

Compare matching trace columns at matching timestamps; the fast paths target an
absolute error at or below `1e-9`. The MUX output is byte-identical and can be
checked with `cmp original.csv turbo.csv`.

Use the same seed for stochastic runs supported by both executables. Record
the effective step and output row count when they are available, since release
differences in either can affect runtime and CSV agreement.

The MAC MCM benchmark uses an external 6 ns testbench with 34 voltage traces.
Copy `MAC_MCM_testbench.cir`, `MAC_MCM.cir` and
`subcircuits/` to two separate scratch directories. Remove the trailing
standalone `FCHECK` annotation from inductor lines in both copies, retaining
the inductor values and all transient settings. Run each binary from its
scratch directory using `-m -V 1 MAC_MCM_testbench.cir`. The testbench's
`.FILE` directive writes `MAC_MCM.csv` in that directory.
