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


The nodal runtime further removes eligible auxiliary equations. Grounded input
phases are prescribed directly, and requested branch quantities are reconstructed
from the original discrete equations. A scaled sparse LDLᵀ solver handles eligible
symmetric systems. KLU remains available for unsupported or numerically unsuitable
blocks. See [runtime options](API.md#runtime-optimizations-in-this-checkout).

The solver groups independent sparse rows into AVX2 lanes on supported x86
systems. It can combine the RHS projection and diagonal scaling in solver
order. The phase-mode runtime also packs junction updates and shares phase
history calculations with eligible shunts. CSV and DAT output use buffered
scientific notation where the C++ library supports it.

## Measured results

The development build was measured on one P-core of an Intel Core i9-12900K
with one JoSIM worker, an effective 0.1 ps timestep, and CSV output.

| Workload | Previous optimized build | Performance branch | Speedup |
|---|---:|---:|---:|
| 1,060-junction MUX | 2.343 s | 1.088 s | 2.15× |
| 100-cell thermal JTL | 0.651 s | 0.499 s | 1.30× |

These are end-to-end median wall times for two local benchmark circuits. The
recorded double-precision traces matched the previous optimized build on both
circuits, including the seeded JTL. Results depend on device eligibility,
matrix structure, requested traces, and the host CPU. The public test suite
includes smaller examples of independent blocks, nodal reduction, and
solver recovery.

To compare binaries on your own deck, use the same netlist, output format and
worker count, for example `josim-cli -m -V 1 --threads 1 -o trial.csv test/ex_dcsfq_jtl_sink.cir`.
Check the effective timestep and computed sample count in the diagnostics
before interpreting the wall times.
