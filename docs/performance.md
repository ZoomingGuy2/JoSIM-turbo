# Runtime and memory

JoSIM stores every internal sample needed by the requested traces. Increasing
the print interval makes the output file smaller, but does not reduce those
internal histories.

For an internal step `h` and stop time `TSTOP`, the double arrays need roughly

\[
N=\lfloor TSTOP/h\rfloor,\qquad M=8N(1+U+S)\ \text{bytes},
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

JoSIM reserves storage for the known sample count and avoids storing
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


Eligible deterministic phase-mode circuits use a direct reduced layout and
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

The default build uses the system allocator to minimize peak RSS. Optional
jemalloc linking (`-DJOSIM_USE_JEMALLOC=ON`) can reduce allocation overhead for
speed-first builds, but retains more dirty pages in the measured workloads. It
changes allocation behavior only; numerical results are unchanged. Input parsing normalizes
whitespace without per-line regular-expression passes, scans `CUS(...)` paths
directly, parses bare numeric literals without the general parameter lookup or
RPN path, constructs components in place, and reserves exact capacity for the
expanded device lists, node/label maps, and compressed matrix storage. Nodal
and affine-expression plans use flat sorted sparse storage.

## Measured results

The baseline is the official Linux x86-64 binary from the
[JoSIM 3.1.0 release](https://github.com/JoeyDelp/JoSIM/releases/tag/v3.1.0).
The [runtime table](https://github.com/ZoomingGuy2/JoSIM-turbo/blob/master/README.md#benchmarks) and the five-circuit table below use
medians of repeated paired end-to-end runs pinned to logical CPU 0 of an Intel
Core i9-12900K, with one Turbo worker. Stock and Turbo ran the same deck,
requested timestep and output grid, and their run order alternated between
repetitions to reduce drift. Repeat counts were five for KSA and JTL, three for
MUX and gen_pp_ipht, and two for MAC MCM. Timings include startup, parsing,
transient simulation and CSV writing. The full-AQFP baseline and reference
timings are separate single runs, listed separately below. The performance table used the optional jemalloc build; the memory
benchmark below uses the default system-allocator build.
The benchmarked Turbo binary was built from this checkout with GCC 16.2.1 in
Release mode, linked with jemalloc, and optimized with `-march=native`,
profile-guided optimization (`-fprofile-generate` training on the timed workloads
and an AQFP reference run, then `-fprofile-use`), and
`-ffp-contract=off`. The contraction setting keeps the scalar reference path's
floating-point operations stock-matching; the algorithmic changes do not
require profile data. These measurements use the default rounded
transmission-line delays.

Maximum absolute error is the largest difference across saved trace samples
matched by timestamp and trace name; voltage and current are compared where both
appear. `byte-identical` means the complete CSV file has the same SHA-256 digest.

| Circuit | Technology | Effective timestep | CSV rows | Original JoSIM 3.1.0 | JoSIM Turbo | Speedup | Max absolute error |
|---|---|---:|---:|---:|---:|---:|---:|
| 1,060-junction MUX testbench | PCL | 0.1 ps | 23,450 | 7.017 s | 0.442 s | 15.86× | byte-identical |
| 4-bit Kogge–Stone adder | RSFQ | 0.25 ps | 4,000 | 2.602 s | 0.278 s | 9.35× | 1 × 10⁻¹² V |
| JTL string | RSFQ-style | 0.25 ps | 8,000 | 4.705 s | 0.429 s | 10.96× | 1 × 10⁻¹⁶ V |
| gen_pp_ipht | RSFQ-style | 0.25 ps | 4,000 | 5.681 s | 0.606 s | 9.38× | 1 × 10⁻¹² V |
| 5,672-junction MAC MCM | RSFQ | 0.25 ps | 24,000 | 57.623 s | 5.254 s | 10.97× | 1 × 10⁻¹³ V |

The MUX timing deck prints power traces; its complete output is byte-identical.
The separate MUX voltage-source validation deck has a maximum error of
1 × 10⁻¹⁶ V.
The full 3.587 ns AQFP deck is reduced by default; the scalar reference path
(`-r`) retains
its 114,796 internal samples and is printed on a 1 ps grid to produce 3,588 CSV
rows. Its stock baseline and reference timings are from separate single runs,
not part of the paired five-circuit table:

| Full AQFP reference regression | Stock baseline | Reference path (`-r`) | Speedup | Output |
|---|---:|---:|---:|---|
| 32-bit AQFP KSA, 3.587 ns | 631.309 s | 495.981 s | ≈1.27× | byte-identical |

The reduced fast path, previously selected with `-c` and using the default
rounded line delays, took 75.988 s (about 8.31× stock), but its maximum current
error was 3.70 × 10⁻⁶ A. Use `-r` when stock-matching arithmetic is required.
The archived stock run used for the memory comparison took 723.883 s and peaked
at 27,184,084 KiB; the 631.309 s figure is a separate clean stock run. The
current memory-default build measured 77.521 s (median of three) on the reduced
path and 463.702 s on the byte-identical `-r` path.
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
8,908 SIMD junction updates. The full AQFP reference path retained all 111,769
unknowns and matched stock's complete CSV, including its SHA-256 digest.

### Memory benchmark

End-to-end peak RSS on the same host, measured with the stock JoSIM 3.1.0
binary and the default system-allocator Turbo build (`-m -V 1`, one worker)
pinned to one logical CPU. Rows are medians of three paired runs, except the
8-bit KSA stock row (one archived voltage-deck run), the full-AQFP stock rows
(one archived run, because stock peaks near 26 GiB), and the full-AQFP
reference-path Turbo row (one earlier run). The full records and harness are in
[benchmarks/memory](https://github.com/ZoomingGuy2/JoSIM-turbo/blob/master/benchmarks/memory/README.md).

| Circuit | Stock RSS | Turbo RSS | RSS reduction | End-to-end speedup | Accuracy vs stock |
|---|---:|---:|---:|---:|---|
| 1,060-junction MUX testbench | 36.97 MiB | 22.80 MiB | 38.3% | 15.47× | byte-identical |
| 8-bit PCL Kogge–Stone adder | 140.86 MiB | 102.87 MiB | 27.0% | 14.93× | 1 × 10⁻¹⁰ V |
| 4-bit Kogge–Stone adder | 65.15 MiB | 31.96 MiB | 50.9% | 8.86× | 1 × 10⁻¹² V |
| JTL string | 47.61 MiB | 27.55 MiB | 42.1% | 10.29× | 1 × 10⁻¹⁶ V |
| gen_pp_ipht | 87.30 MiB | 45.00 MiB | 48.5% | 8.77× | 1 × 10⁻¹² V |
| 5,672-junction MAC MCM | 141.08 MiB | 69.85 MiB | 50.5% | 10.59× | 1 × 10⁻¹³ V |
| 32-bit AQFP KSA, 3.587 ns (reduced)* | 26,546.96 MiB | 274.40 MiB | 99.0% | 9.34× | 3.70 × 10⁻⁶ A |
| 32-bit AQFP KSA, 3.587 ns (`-r`) | 26,546.96 MiB | 26,030.54 MiB | 1.9% | 1.56× | byte-identical |

\* The huge full-AQFP reduction is dominated by stock JoSIM retaining
unrequested internal histories for all 7,517 ideal transmission lines; stock
and the scalar `-r` path keep roughly 30,000 line histories at 114,796 samples,
or about 26 GiB. The CLI block runtime keeps only requested traces and bounded
delay buffers, so this is primarily stock JoSIM's unoptimized handling of ideal
transmission lines, not the new compact component-storage changes. The full 3.587 ns AQFP stock run
took 723.883 s and peaked at 27,184,084 KiB; Turbo used the default reduced path
and took 77.521 s (median of three). Its maximum current error on this deck is
3.70 × 10⁻⁶ A; use `-r` for stock-matching arithmetic. The `-r` run took
463.702 s with a byte-identical CSV but still peaked at 26,030 MiB. The
transient still retains its complete internal history while it runs, so a
decimated print grid does not reduce that working set yet. The output and
cold-state releases above reduce peak around and after the solve. The memory
tricks are detailed in the
[README memory section](https://github.com/ZoomingGuy2/JoSIM-turbo/blob/master/README.md#memory-wins).

### Standalone example benchmarks

The three standalone examples directly under `test/` are the corresponding rows
of the paired table above. Their end-to-end timings (including startup and
output) are repeated here for convenience.

| Netlist | JoSIM 3.1.0 (ms) | JoSIM Turbo (ms) | Speedup | Max absolute error |
|---|---:|---:|---:|---:|
| [ex_gen_pp_ipht.cir](https://github.com/ZoomingGuy2/JoSIM-turbo/blob/master/test/ex_gen_pp_ipht.cir) | 5,680.6 | 605.6 | 9.38× | 1 × 10⁻¹² V |
| [ex_jtl_string.cir](https://github.com/ZoomingGuy2/JoSIM-turbo/blob/master/test/ex_jtl_string.cir) | 4,705.0 | 429.5 | 10.96× | 1 × 10⁻¹⁶ V |
| [ex_ksa4bit.cir](https://github.com/ZoomingGuy2/JoSIM-turbo/blob/master/test/ex_ksa4bit.cir) | 2,602.4 | 278.4 | 9.35× | 1 × 10⁻¹² V |

[`ex_jtl_basic.cir`](https://github.com/ZoomingGuy2/JoSIM-turbo/blob/master/test/ex_jtl_basic.cir) includes a 480-point model I–V
sweep before its two-junction transient. To time only the transient, remove the
`.IV` directive from a scratch copy.

### Accuracy benchmark

Lossless-line delays are rounded to the nearest internal timestep by default.
The optional `-A`/`--accuracy` flag keeps fractional delays, using accepted
history interpolation and implicit current-sample coupling for sub-step
delays. On the
[AQFP Sum 11 four-junction benchmark](https://github.com/ZoomingGuy2/JoSIM-turbo/blob/master/benchmarks/accuracy/README.md),
enabling the flag reduced the 3339 ps current error against the WRspice
physical-delay reference from 1.626582 µA to 0.183397 µA. It is intentionally
off by default; see [Accuracy](https://github.com/ZoomingGuy2/JoSIM-turbo/blob/master/README.md#accuracy) for the comparison table
and the benchmark runner.

## Reproducing a comparison

Run both binaries on the same netlist with the same requested transient and
print settings, and pin each run to the same core. For example, the public
[4-bit Kogge–Stone adder](https://github.com/ZoomingGuy2/JoSIM-turbo/blob/master/test/ex_ksa4bit.cir) can be run as follows using
absolute paths to the binaries:

```sh
taskset -c 0 "$ORIGINAL_JOSIM" -m -V 1 -o original.csv test/ex_ksa4bit.cir
taskset -c 0 "$JOSIM_TURBO" -m -V 1 --threads 1 -o turbo.csv test/ex_ksa4bit.cir
```

Compare matching trace columns at matching timestamps; the fast paths target an
absolute error at or below `1e-9`. Some outputs, including MUX and the full AQFP
reference path, are byte-identical and can be checked with `cmp original.csv
turbo.csv`.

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
