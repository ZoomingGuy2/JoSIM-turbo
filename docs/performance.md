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


The nodal runtime further removes eligible auxiliary equations, including linear
capacitor branch currents. It carries the capacitor phase history between
steps and reconstructs requested branch quantities from the original discrete
equations. Grounded input phases are prescribed directly. A scaled sparse LDLᵀ
solver handles eligible symmetric systems. KLU remains available for unsupported
or numerically unsuitable blocks. See [runtime options](API.md#runtime-optimizations-in-this-checkout).

The solver groups independent sparse rows into AVX2 lanes on supported x86
systems. It can combine the RHS projection and diagonal scaling in solver
order. The phase-mode runtime also packs junction updates and shares phase
history calculations with eligible shunts. CSV and DAT output use buffered
scientific notation where the C++ library supports it.

## Measured results

The baseline is the original, unmodified
[JoSIM 2.6.8](https://github.com/JoeyDelp/JoSIM/releases/tag/v2.6.8) Linux binary.
The [runtime table](../README.md#benchmarks) uses interleaved runs on logical
CPU 0 of an Intel Core i9-12900K. Each MUX, Kogge–Stone adder, and JTL string
time is the median of three runs per binary. For MAC MCM, the medians use two
original runs and three Turbo runs. These are end-to-end timings that include
startup, parsing, transient simulation, and CSV writing.

The CSV comparison first checks the file bytes, then pairs rows by timestamp
and columns by trace name. Each pair has the same trace headers. On these
decks, JoSIM 2.6.8 produces one fewer output row, and the traces also differ
numerically at some shared timestamps.

| Circuit | Requested timestep | CSV rows, original / Turbo | Max difference on shared samples |
|---|---:|---:|---:|
| 1,060-junction MUX | 0.1 ps | 23,449 / 23,450 | 1 × 10⁻⁶ rad |
| 5,672-junction MAC MCM | 0.25 ps | 23,999 / 24,000 | 1 × 10⁻¹⁰ V |
| 4-bit Kogge–Stone adder | 0.25 ps | 3,999 / 4,000 | 1 × 10⁻¹⁰ V |
| JTL string | 0.25 ps | 7,999 / 8,000 | 1 × 10⁻¹⁴ V |

The original binary's SHA-256 is
`04e79dfd89911dd0583236a2d9eda0c18146ed10638f4ac908a4c4dc27b89c9b`.
The MUX, Kogge–Stone adder, and JTL string Turbo results use source commit
`a336b08`. The MAC MCM Turbo result uses the runtime with linear-capacitor
reduction enabled. Both builds used GCC 16.2.1 in Release mode. The MAC MCM
retained 21,137 of 68,902 solver unknowns and completed at the requested
0.25 ps timestep with one symmetric solve block and zero fallbacks.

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
the inductor values and all transient settings. The original binary produced
byte-identical output before and after removing these markers. Run each binary from its
scratch directory using `-m -V 1 MAC_MCM_testbench.cir`. The testbench's
`.FILE` directive writes `MAC_MCM.csv` in that directory.
