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
phases after the solve. On each worker, lines with the same delay store outgoing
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
in solver order. The phase-mode runtime also batches junction updates, shunt
updates and sparse RHS projection and reconstruction. It reuses settled bias
stamps and shares phase histories with eligible shunts. CSV and DAT output use
buffered scientific notation where the C++ library supports it.

When the system has `libjemalloc`, CMake links it into the CLI and worker by
default (`-DJOSIM_USE_JEMALLOC=OFF` disables this). It changes allocation
behavior only; numerical results are unchanged.

## Measured results

The baseline is the official Linux x86-64 binary from the
[JoSIM 3.1.0 release](https://github.com/JoeyDelp/JoSIM/releases/tag/v3.1.0).
The [runtime table](../README.md#benchmarks) uses interleaved runs pinned to
logical CPU 0 of an Intel Core i9-12900K, with one Turbo worker. The
Kogge–Stone adder and JTL string use the median of five runs per binary. The
MUX and MAC MCM use two runs per binary.
These are end-to-end timings that include startup, parsing, transient simulation,
and CSV writing. Both executables used the requested timestep on every run.

Maximum voltage error is the largest absolute difference across saved voltage
samples matched by timestamp and trace name. The MUX timing runs print phase.
For its voltage comparison, both simulators print voltage at the same 32
probe nodes on the same output grid.

| Circuit | Technology | Requested timestep | CSV rows, original / Turbo | Max voltage error |
|---|---|---:|---:|---:|
| 1,060-junction MUX testbench | PCL | 0.1 ps | 23,450 / 23,450 | 1 × 10⁻¹⁶ V |
| 5,672-junction MAC MCM | RSFQ | 0.25 ps | 24,000 / 24,000 | 1 × 10⁻¹³ V |
| 4-bit Kogge–Stone adder | RSFQ | 0.25 ps | 4,000 / 4,000 | 1 × 10⁻¹² V |
| JTL string | RSFQ-style | 0.25 ps | 8,000 / 8,000 | 1 × 10⁻¹⁶ V |

The official `JoSIM-v3.1.0-linux-x64-rhel6.tar.gz` archive was verified against
its published SHA-256. Its executable has SHA-256
`62b3c43fbea1ebb57e3685f52f0124e6d0f7b35901dac1a7a5c3efa2a622a6f8`.
All Turbo benchmarks use source commit `a3ebd6f`, built with GCC 16.2.1
in Release mode. Turbo retained 7,823 of 68,902 solver unknowns on MAC MCM and
completed at the requested 0.25 ps timestep with one symmetric solve block
and zero fallbacks.

The 4-bit Kogge–Stone adder deck contains 241 `T` transmission-line elements.
Turbo reduced the system from 24,410 to 4,313 unknowns with one symmetric solve
block, 2,092 SIMD junction updates per step, and zero solver fallbacks. The JTL
string retained 4,011 of 24,070 unknowns. An additional phase-output run on
each circuit matched upstream JoSIM 3.1.0 at the CSV's printed precision for
all probed phases.

### Standalone example benchmarks

The table includes standalone examples directly under `test/` whose circuit
transient takes at least 100 ms on official JoSIM 3.1.0. End-to-end timings
include startup and output. Both binaries use default phase analysis and run
on logical CPU 0, with one Turbo worker. Times are medians of three runs per
binary for `ex_gen_pp_ipht.cir` and five per binary for the other examples.
Voltage errors use printed values at matching CSV timestamps.

| Netlist | JoSIM 3.1.0 (ms) | JoSIM Turbo (ms) | Speedup | Max voltage error |
|---|---:|---:|---:|---:|
| [ex_gen_pp_ipht.cir](../test/ex_gen_pp_ipht.cir) | 5,651.26 | 1,125.97 | 5.02× | 1 × 10⁻¹² V |
| [ex_jtl_string.cir](../test/ex_jtl_string.cir) | 4,704.61 | 712.37 | 6.60× | 1 × 10⁻¹⁶ V |
| [ex_ksa4bit.cir](../test/ex_ksa4bit.cir) | 2,602.63 | 486.26 | 5.35× | 1 × 10⁻¹² V |

[`ex_jtl_basic.cir`](../test/ex_jtl_basic.cir) runs a 480-point model I–V
sweep before its two-junction transient. The full deck took 765 ms on original
JoSIM and 553 ms on Turbo. With the `.IV` directive removed from a scratch
copy, the transient took 8.62 ms and 4.12 ms, respectively.

## Reproducing a comparison

Run both binaries on the same netlist with the same requested transient and
print settings, and pin each run to the same core. For example, the public
[4-bit Kogge–Stone adder](../test/ex_ksa4bit.cir) can be run as follows using
absolute paths to the binaries:

```sh
taskset -c 0 "$ORIGINAL_JOSIM" -m -V 1 -o original.csv test/ex_ksa4bit.cir
taskset -c 0 "$JOSIM_TURBO" -m -V 1 --threads 1 -o turbo.csv test/ex_ksa4bit.cir
cmp original.csv turbo.csv
```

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
