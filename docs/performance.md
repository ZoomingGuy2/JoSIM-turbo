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
when the coupled-inductor reduction is active (automatic for short runs and
forceable with `-c`), grounded zero-ohm resistor constraints, and lossless
transmission-line port currents. It also
eliminates low-degree node phases and reconstructs live
phases after the solve. Deterministic parallel capacitors with identical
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
rows. Both scalar and SIMD solves combine RHS projection and diagonal scaling
in solver order. Padded groups pack uneven independent rows, and compact
transform packets drive unrolled AVX2 projection and reconstruction. The
phase-mode runtime also batches junction, shunt, capacitor and voltage-source
updates; steady-state packets omit histories used only for final diagnostics
and flush them during the final steps. It reuses settled bias stamps and shares
phase histories with eligible shunts. CSV and DAT output use
buffered scientific notation where the C++ library supports it.

When the system has `libjemalloc`, CMake links it into the CLI and worker by
default (`-DJOSIM_USE_JEMALLOC=OFF` disables this). It changes allocation
behavior only; numerical results are unchanged. Input parsing normalizes
whitespace without per-line regular-expression passes.

## Measured results

The baseline is the official Linux x86-64 binary from the
[JoSIM 3.1.0 release](https://github.com/JoeyDelp/JoSIM/releases/tag/v3.1.0).
The [runtime table](../README.md#benchmarks) and the six-circuit table below use
clean paired end-to-end runs pinned to logical CPU 2 of an Intel Core i9-12900K,
with one Turbo worker. Stock and Turbo ran back-to-back on the same deck,
requested timestep and output grid. Timings include startup, parsing, transient
simulation and CSV writing. These are single paired runs per binary, not
multi-run medians; the full-AQFP baseline and reference timings are separate
runs, listed separately below.
The benchmarked Turbo binary was built from commit `ba5f095` with GCC 16.2.1 in
Release mode and linked with jemalloc.

Maximum absolute error is the largest difference across saved trace samples
matched by timestamp and trace name; voltage and current are compared where both
appear. `byte-identical` means the complete CSV file has the same SHA-256 digest.

| Circuit | Technology | Effective timestep | CSV rows | Original JoSIM 3.1.0 | JoSIM Turbo | Speedup | Max absolute error |
|---|---|---:|---:|---:|---:|---:|---:|
| 1,060-junction MUX testbench | PCL | 0.1 ps | 23,450 | 6.804 s | 0.539 s | 12.62× | byte-identical |
| 4-bit Kogge–Stone adder | RSFQ | 0.25 ps | 4,000 | 2.538 s | 0.383 s | 6.63× | 1 × 10⁻¹² V |
| JTL string | RSFQ-style | 0.25 ps | 8,000 | 4.563 s | 0.575 s | 7.93× | 1 × 10⁻¹⁶ V |
| gen_pp_ipht | RSFQ-style | 0.25 ps | 4,000 | 5.606 s | 0.785 s | 7.15× | 1 × 10⁻¹² V |
| 5,672-junction MAC MCM | RSFQ | 0.25 ps | 24,000 | 56.612 s | 6.266 s | 9.04× | 1 × 10⁻¹³ V |
| 32-bit AQFP KSA, 500 ps | AQFP | 0.03125 ps | 501 | 98.736 s | 13.327 s | 7.41× | 1 × 10⁻¹² V, 1 × 10⁻¹³ A |

The MUX timing deck prints power traces; its complete output is byte-identical.
The 500 ps AQFP deck uses the fast reduced path. The full 3.587 ns AQFP run uses
the stock-matching scalar reference path; its 114,796 internal samples are
printed on a 1 ps grid to produce 3,588 CSV rows. Its stock baseline and current
reference timings are from separate runs, not part of the paired six-circuit
table:

| Full AQFP regression | Stock baseline | Reference path | Speedup | Output |
|---|---:|---:|---:|---|
| 32-bit AQFP KSA, 3.587 ns | 723.883 s | 553.824 s | ≈1.31× | byte-identical |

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
blocks. The 500 ps AQFP case retained 40,565 of 111,769 unknowns with 8,908 SIMD
junction updates. The full AQFP reference path retained all 111,769 unknowns
and matched stock's complete CSV, including its SHA-256 digest.

### Standalone example benchmarks

The three standalone examples directly under `test/` are the corresponding rows
of the paired table above. Their end-to-end timings (including startup and
output) are repeated here for convenience.

| Netlist | JoSIM 3.1.0 (ms) | JoSIM Turbo (ms) | Speedup | Max absolute error |
|---|---:|---:|---:|---:|
| [ex_gen_pp_ipht.cir](../test/ex_gen_pp_ipht.cir) | 5,606.0 | 784.5 | 7.15× | 1 × 10⁻¹² V |
| [ex_jtl_string.cir](../test/ex_jtl_string.cir) | 4,562.7 | 575.3 | 7.93× | 1 × 10⁻¹⁶ V |
| [ex_ksa4bit.cir](../test/ex_ksa4bit.cir) | 2,538.4 | 383.0 | 6.63× | 1 × 10⁻¹² V |

[`ex_jtl_basic.cir`](../test/ex_jtl_basic.cir) includes a 480-point model I–V
sweep before its two-junction transient. To time only the transient, remove the
`.IV` directive from a scratch copy.

## Reproducing a comparison

Run both binaries on the same netlist with the same requested transient and
print settings, and pin each run to the same core. For example, the public
[4-bit Kogge–Stone adder](../test/ex_ksa4bit.cir) can be run as follows using
absolute paths to the binaries:

```sh
taskset -c 2 "$ORIGINAL_JOSIM" -m -V 1 -o original.csv test/ex_ksa4bit.cir
taskset -c 2 "$JOSIM_TURBO" -m -V 1 --threads 1 -o turbo.csv test/ex_ksa4bit.cir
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
