# JoSIM Turbo
### Superconducting circuit simulator

JoSIM Turbo is an independently maintained performance-focused derivative of
[JoSIM](https://github.com/JoeyDelp/JoSIM), originally developed by Johannes
Delport. This project is based on upstream commit
[`febd56f`](https://github.com/JoeyDelp/JoSIM/commit/febd56f6fc97773c14d6ff02267cb6d9c851bbb4)
and retains the upstream history and [MIT license](LICENSE).

- **Smaller transient systems.** For eligible current-driven inductive trees,
  infer branch currents from Kirchhoff’s current law and stamp their mutual
  coupling into the remaining equations. Schur-complement reduction removes
  eligible junction auxiliary variables, branch currents for resistors,
  uncoupled inductors and capacitors, lossless transmission-line port currents,
  grounded ideal voltage and phase source constraints, and selected low-degree
  node phases.
  Reconstruct variables when device histories, traces, or residual checks need them.
  At runtime, lossless-line waves and voltage-source phase histories are
  advanced locally from the solved node phases. Junction voltages are derived
  from phase history on reduced blocks; blocks that solve the full system keep
  the solved junction-voltage state for stock-matching accuracy. Reduced blocks
  therefore avoid reconstructing those auxiliary variables on ordinary steps.
  Short runs also eliminate small mutually coupled inductor groups; long coupled
  runs use the scalar reference path so nonlinear trajectories stay stock-matched.
- **Faster sparse solves.** Use scaled sparse LDLᵀ with residual checks and
  KLU fallback. Reuse KLU symbolic analysis for matching sparsity patterns and
  reuse the pivot order when refactorization passes numerical checks.
  Fill-reducing ordering and graph separators expose independent rows in
  narrow circuits. Both scalar and SIMD solves combine right-hand-side projection
  and diagonal scaling in solver order. Padded SIMD sweep groups keep uneven
  independent rows packed, and compact transform packets feed unrolled AVX2
  projection and reconstruction. Component-aware separator ordering exposes wide
  independent levels on large coupled systems. Normal runs compile affine maps
  only for observed variables; full-state residual checks replay the recorded
  eliminations numerically. Reconstruction is certified by checking the produced
  outputs instead of rescanning the whole right-hand side.
- **Single-core timestep kernels.** Compact device records stamp into
  solver-local buffers. Runtime-dispatched AVX2 batches junction updates and
  sine evaluation, resistor and shunt updates, sparse triangular sweeps,
  projection, reconstruction, capacitor and voltage-source stamping, and
  finite-value checks. Precompute timestep
  coefficients, share compatible junction and shunt histories, and defer
  diagnostic history updates until the final steps.
- **Less setup and source work.** Index scoped junction models, patch sparse
  matrix coefficients at known offsets, and reuse nonlinear-solve buffers.
  Precompute current-source injection locations, share source evaluations within
  each step, track piecewise waveform intervals with cursors, and retain settled
  bias stamps. Merge deterministic parallel capacitors with identical terminals
  when their labels are not requested, and normalize whitespace without per-line
  regular expressions. Compute each outgoing transmission-line wave once and
  store it in a bounded delay buffer. Optional jemalloc linking can reduce
  setup allocation overhead for speed-first builds; it is off by default
  because the system allocator has lower peak RSS here. Use flat
  sorted sparse rows and affine expressions, in-place component construction,
  exact capacity reservations, and a fast path for bare numeric literals. CUS
  path normalization scans each line directly rather than running a regular
  expression over it.
- **Faster thermal-noise runs.** Reuse noise interpolation calculations and
  run eligible single-block junction and resistor thermal noise through the
  compact device path. Preserve seeded draw order and the junction’s
  conductance-dependent noise amplitude during switching.
- **Lower peak memory.** Store rare colored-noise state and per-device noise
  functions out of line, avoid retaining subcircuit node-name strings, consume
  histories as output traces are built, and release cold netlist, matrix and
  solver state before formatting. The default build uses the system allocator;
  jemalloc is optional. See [Memory wins](#memory-wins).
- **Optional independent-block workers.** Run disconnected equation blocks
  with worker-local state and no per-timestep synchronization. Schedule larger
  blocks first. The CLI defaults to one worker, and `--threads` enables
  independent-block parallelism.
- **Less waveform and trial overhead.** Preallocate waveform storage, retain
  the histories needed for requested traces, and buffer CSV and DAT formatting.
  The persistent `josim-worker` reuses parsed, expanded netlist templates for
  compatible numeric sweeps and returns phase events directly, saving process
  launches, repeated netlist expansion, and CSV round trips.
- **Fast default and reference mode.** Coupled-inductor Schur reduction is
  automatic for all positive stop times; `-r`/`--reference` forces the full
  scalar path. With the default rounded line delays this reference follows
  stock arithmetic.
- **Optional physical line delays.** By default, ideal transmission-line delays
  are rounded to the nearest internal timestep. `-A`/`--accuracy` (alias
  `--accurate-delays`) keeps fractional delays, interpolates accepted history,
  and treats sub-step delays implicitly. See [Accuracy](#accuracy).

See [runtime and memory](docs/performance.md) for eligibility and measured results.

## Performance and memory goal

JoSIM Turbo aims to run the same transient simulation faster while keeping every
saved trace sample within `1e-9` absolute of stock JoSIM when transmission-line
delays are rounded to the timestep (the default). It also treats lower peak
memory as a first-class goal: the storage changes below preserve the same
double-precision arithmetic and output semantics rather than trading accuracy
for a smaller footprint. In the benchmarks below, the fast paths differ by at
most `1e-10` V and `1e-13` A. The MUX power traces are byte-identical. The
stock-matching full 32-bit AQFP regression uses the scalar reference path
(`-r`) so its nonlinear trajectory stays stock-matched rather than relying on
reduced arithmetic. Use `-A`/`--accuracy` when physical fractional
line delays matter more than compatibility with stock rounding; see
[Accuracy](#accuracy).

Public speed comparisons use an original, unmodified JoSIM release on the same
machine, with the same netlist, requested timestep, output grid, worker count,
and random seed where applicable. We measure end-to-end time, including parsing
and CSV writing, and check the effective timestep and maximum absolute trace
error. The [benchmark results](docs/performance.md#measured-results) report
runtime and maximum absolute trace error for the reference suite.

## Benchmarks

Single-core end-to-end runtime, including CSV output, on an Intel Core i9-12900K.

| Circuit | Technology | Original JoSIM 3.1.0 | JoSIM Turbo | Speedup | Max absolute error |
|---|---|---:|---:|---:|---:|
| 1,060-junction MUX testbench | PCL | 7.017 s | 0.442 s | 15.86× | byte-identical |
| 8-bit Kogge–Stone adder | PCL | 195.201 s | 12.975 s | 15.04× | 1 × 10⁻¹⁰ V |
| [4-bit Kogge–Stone adder](test/ex_ksa4bit.cir) | RSFQ | 2.602 s | 0.278 s | 9.35× | 1 × 10⁻¹² V |
| [JTL string](test/ex_jtl_string.cir) | RSFQ-style | 4.705 s | 0.429 s | 10.96× | 1 × 10⁻¹⁶ V |
| [gen_pp_ipht](test/ex_gen_pp_ipht.cir) | RSFQ-style | 5.681 s | 0.606 s | 9.38× | 1 × 10⁻¹² V |
| 5,672-junction MAC MCM | RSFQ | 57.623 s | 5.254 s | 10.97× | 1 × 10⁻¹³ V |

Unless noted, this table uses the default rounded transmission-line delays and
the reduced path for short runs.

The 8-bit PCL adder result is from one pair of runs on logical CPU 0 using a
Release build of Turbo commit `0eff8d5` with jemalloc, `-march=native`, and
`-ffp-contract=off`. Both simulators ran the full 13.162 ns transient with a
0.02 ps effective timestep and a 0.1 ps output grid. Across the 16 saved node
voltage traces, 128 of 2,105,920 values differed.

The other five circuits use paired end-to-end runs on logical CPU 0, with one
Turbo worker and the same requested timestep and output grid for both binaries.
Where runs were repeated, the table reports the medians. The measured Turbo
binary was built with GCC 16.2.1 in Release mode, linked with jemalloc, and optimized
with `-march=native`, profile-guided optimization, and `-ffp-contract=off`. The
contraction setting keeps the scalar reference path's floating-point operations
stock-matching; the algorithmic changes do not require profile data. That table
predates the memory-default allocator change; the [memory benchmark](#memory-wins)
uses the default system-allocator build. See the
[benchmark methodology](docs/performance.md#measured-results) for repeat counts,
solver sizes, row counts, and the full-AQFP regression baseline.

The full 3.587 ns AQFP KSA deck (3,588 output rows from 114,796 internal samples)
is the long-run regression case. The stock baseline took 631.309 s; the final
stock-matching scalar reference path (`-r`) took 495.981 s with a byte-identical
CSV (about 1.27×). Coupled-inductor reduction is now automatic by default. The
reduced fast path, previously selected with `-c` and using the default rounded
line delays, took 75.988 s (about 8.31×) but raised the maximum current error to
3.70 × 10⁻⁶ A, so the full deck does not satisfy the 10⁻⁹ trace tolerance on
the reduced path. Use `-r` when stock-matching arithmetic is required. The
archived stock run used for the memory comparison below took 723.883 s and
peaked at 27,184,084 KiB; the 631.309 s figure is a separate clean stock run.
The current memory-default build measured 77.521 s (median of three) on the
reduced path and 463.702 s on the byte-identical `-r` path.

## Memory wins

Peak resident memory is measured end to end, including parsing, the transient,
and output conversion, with the official JoSIM 3.1.0 Linux x86-64 binary and
this checkout's default build (system allocator, one Turbo worker, `-m -V 1`).
Rows are paired stock/Turbo runs on one logical CPU, using medians of three
repetitions unless noted. RSS is `ru_maxrss` in MiB from `wait4`; the speedup is
from the same runs. The 8-bit KSA rows use the voltage-output validation deck;
stock there is one archived run and Turbo is the median of three. The full AQFP
stock figures are one archived run because stock peaks near 26 GiB there, and
the full AQFP reference-path Turbo figure is one earlier run.

| Circuit | Stock RSS | Turbo RSS | RSS reduction | End-to-end speedup | Accuracy vs stock |
|---|---:|---:|---:|---:|---|
| 1,060-junction MUX testbench | 36.97 MiB | 22.80 MiB | 38.3% | 15.47× | byte-identical |
| 8-bit PCL Kogge–Stone adder | 140.86 MiB | 102.87 MiB | 27.0% | 14.93× | 1 × 10⁻¹⁰ V |
| [4-bit Kogge–Stone adder](test/ex_ksa4bit.cir) | 65.15 MiB | 31.96 MiB | 50.9% | 8.86× | 1 × 10⁻¹² V |
| [JTL string](test/ex_jtl_string.cir) | 47.61 MiB | 27.55 MiB | 42.1% | 10.29× | 1 × 10⁻¹⁶ V |
| [gen_pp_ipht](test/ex_gen_pp_ipht.cir) | 87.30 MiB | 45.00 MiB | 48.5% | 8.77× | 1 × 10⁻¹² V |
| 5,672-junction MAC MCM | 141.08 MiB | 69.85 MiB | 50.5% | 10.59× | 1 × 10⁻¹³ V |
| 32-bit AQFP KSA, 3.587 ns (reduced)* | 26,546.96 MiB | 274.40 MiB | 99.0% | 9.34× | 3.70 × 10⁻⁶ A |
| 32-bit AQFP KSA, 3.587 ns (`-r`) | 26,546.96 MiB | 26,030.54 MiB | 1.9% | 1.56× | byte-identical |

\* The full-AQFP reduction is dominated by stock JoSIM retaining unrequested
internal histories for all 7,517 ideal transmission lines; stock and the scalar
`-r` path keep roughly 30,000 line histories at 114,796 samples, or about 26 GiB.
The CLI block runtime keeps only requested traces and bounded delay buffers, so
this is primarily stock JoSIM's unoptimized handling of ideal transmission
lines, not the new compact component-storage changes. The full 3.587 ns AQFP stock run took
723.883 s and peaked at 27,184,084 KiB; Turbo used the default reduced path and
took 77.521 s (median of three). Its maximum current error on this deck is
3.70 × 10⁻⁶ A; use `-r` for stock-matching arithmetic. The `-r` run took
463.702 s with a byte-identical CSV but still peaked at 26,030 MiB. The other
benchmarked circuits have 0–241 transmission lines, so their peaks are
dominated by requested histories and solver/component storage instead. The AQFP
KSA stock peak is a single archived run because rerunning it requires about
26 GiB of RAM. The MUX output remained byte-identical. All 43 CTest targets pass,
including the reference-mode and noise regressions. The full measurement data
and the reproduction harness are in [benchmarks/memory](benchmarks/memory/README.md).

Where the savings come from:

- **Unrequested transmission-line histories are dropped.** The CLI block
  runtime sets `retainLineHistories=false`, keeping requested traces and
  bounded delay buffers rather than every line's internal port/current history.
  Stock and the scalar `-r` path retain those histories for all lines. This is
  the dominant full-AQFP effect and is much smaller on circuits with few or no
  lines; it is a pre-existing block-runtime behavior rather than one of the new
  component-storage changes below.

- **Out-of-line colored-noise state.** `Function` no longer embeds its
  200-byte `PNoiseState` inside every waveform object; the state is allocated
  only for `PNOISE`, `FNOISE`, and `ICNOISE`. This shrinks every source and
  device noise function, including the many functions that are never stochastic.
- **Indirect per-device noise functions.** `JJ` and `Resistor` store their rare
  thermal/IC noise functions through a small deep-copying handle
  (`IndirectFunction`) instead of inline `std::optional<Function>` members.
  On this GCC build the component variant drops from 1,272 to 680 bytes. That
  fixed cost matters for large hierarchical netlists with tens of thousands of
  devices.
- **Subcircuit node names are not copied into component storage.** Interned
  subcircuit instances are identified by labels containing `|`; the optional
  sanity check uses the subcircuit definitions instead. Top-level node names
  remain for `-s`.
- **The optional sanity check no longer copies the whole circuit.** Its
  argument is a `const Components&`; the previous by-value signature copied the
  complete device vector even when the check was disabled.
- **Cold parse-time storage is released early.** After IV and expansion the CLI
  drops the original main design, old model-token table, subcircuit lookup and
  expanded-origin map. It also releases the retry-only expanded netlist, model
  table and node aliases during the transient; if a timestep retry occurs, the
  CLI reparses the original input on demand.
- **Generic components and setup metadata are released at block setup.**
  Once block state has copied the compact devices and current controls, the
  large generic component variant, node map, connectivity map and (after their
  last use) compact device arrays are freed. Transmission-line circuits keep the
  generic devices until their line setup is complete. This is what takes MAC
  MCM below 70 MiB without changing its output.
- **Output consumes histories instead of stacking on them.** The CLI tracks
  the last use of each retained matrix and source-current history. After the
  final trace that needs a history is built, that history is freed; output
  conversion therefore does not coexist with every solver history at peak.
  Library callers keep the default behavior and can opt in with the
  `Output(..., true)` / `write_output(..., true)` overloads.
- **Result histories and solver scratch are compact.** The per-unknown result
  history uses a pointer-sized handle instead of an inline optional vector, and
  the transient graph uses 32-bit scratch indices with exact capacity
  reservations. After the transient, the CLI frees KLU numeric/symbolic state,
  block and compact-device buffers, matrix/component storage, and sparse rows;
  only the requested result histories and trace metadata remain for output.
- **The default allocator is the system allocator.** jemalloc can reduce
  allocation overhead for allocation-heavy workloads, but it retains more dirty
  pages and increased measured RSS by several MiB. It remains available with
  `-DJOSIM_USE_JEMALLOC=ON` for speed-first builds.

The transient still retains the full internal history during simulation, so
decimated `.PRINT` grids do not yet reduce that working set; the storage
estimate in [runtime and memory](docs/performance.md) remains the bound for
that phase. The output and cold-state releases above reduce the peak around and
after the solve without changing arithmetic.

## Accuracy

By default, each lossless transmission-line delay is rounded to the nearest
internal timestep, preserving the legacy behavior and fast reduced path.
`-A`/`--accuracy` (alias `--accurate-delays`) instead keeps the exact fractional
delay: delays of one step or more interpolate accepted port history, and
sub-step delays include the current-sample contribution implicitly. Integer
multiples of the timestep keep the original arithmetic in either mode.

The [AQFP Sum 11 four-junction benchmark](benchmarks/accuracy/README.md) uses
ideal transmission lines and a WRspice physical-delay reference. At 3339 ps:

| Mode | Current at 3339 ps (µA) | Absolute error vs WRspice (µA) | RMS 3333–3344 ps (µA) | Descending crossing (ps) |
|---|---:|---:|---:|---:|
| Rounded (default) | 1.687913 | 1.626582 | 1.161801 | 3339.4693 |
| Fractional (`-A` / `--accuracy`) | 3.131098 | 0.183397 | 0.119333 | 3339.9759 |
| WRspice physical delay | 3.314495 | 0 | 0 | 3340.0254 |

The benchmark is included as `benchmarks/accuracy` and runs as
`regression::accuracy` in CTest. Direct runs use:

```sh
josim-cli -m -o rounded.csv benchmarks/accuracy/near_time_dense.cir
josim-cli -m -A -o accurate.csv benchmarks/accuracy/near_time_dense.cir
```

Reproduce the table with:

```sh
python3 benchmarks/accuracy/run_accuracy.py build/dev/josim-cli
```

Accuracy mode changes the reduced matrix for sub-step lines and can therefore be
slower on large line-heavy AQFP circuits; it is intentionally off by default.

---

## Full Documentation

Please see full documentation here:
[JoSIM Documentation](https://joeydelp.github.io/JoSIM)

## Overview

JoSIM was developed under IARPA contract SuperTools(via the U.S. Army Research Office grant W911NF-17-1-0120).

JoSIM is an open-source transient circuit simulator for superconducting
electronics, including Josephson junctions. It reads SPICE-style netlists and
solves the resulting sparse system with KLU. Voltage and phase analysis are
available through a command-line executable and a C++ library.

JoSIM implements the RCSJ junction model, parameter expressions and hierarchical
subcircuits. Results can be written as CSV, DAT or raw SPICE output. Gate-controlled
junctions and white/colored noise sources are also supported.

JoSIM takes a *.cir* file as input and produces a *.dat/.csv* file as output.

[Upstream GitHub Releases](https://github.com/JoeyDelp/JoSIM/releases) provide the
official JoSIM binaries. Build this branch from source to use its performance changes.

Source builds require C++17, C11 and CMake/CTest 3.21 or newer. CMake fetches and
verifies the pinned SuiteSparse sources on the first configure.

```bash
cmake -S . -B build/dev -DCMAKE_BUILD_TYPE=Release
cmake --build build/dev --config Release --parallel 4
ctest --test-dir build/dev -C Release --output-on-failure --timeout 90
build/dev/josim-cli -o build/example.csv test/ex_dcsfq_jtl_sink.cir
```

Windows uses `build/dev/Release/josim-cli.exe` with a multi-configuration
generator. See the [build instructions](docs/DEVELOPMENT.md) for dependencies
and installed-library consumers, and [compatibility guidance](docs/compatibility.md)
for changes affecting existing circuits and C++ applications.

The default build uses the system allocator to keep peak RSS low. Configure
with `-DJOSIM_USE_JEMALLOC=ON` to link jemalloc into the CLI and worker for
allocation-heavy, speed-first builds; numerical results are unchanged.

The CLI defaults to one simulator worker. Use `-V 1` to display the effective
timestep, solver size, and the fast paths selected for a given netlist.

Referencing:

[JoSIM — Superconductor SPICE Simulator](https://ieeexplore.ieee.org/document/8633946/)

See [third-party notices](THIRD_PARTY_NOTICES.md) for components with separate licenses.

If you find this tool useful, you can help keep it alive by \
[!["Buy Me A Coffee"](https://www.buymeacoffee.com/assets/img/custom_images/orange_img.png)](https://www.buymeacoffee.com/joeydelp) \
or via \
[![](https://img.shields.io/static/v1?label=Sponsor&message=%E2%9D%A4&logo=GitHub&color=%23fe8e86)](https://github.com/sponsors/JoeyDelp)

---

## Building and current changes

- [Build and test instructions](docs/DEVELOPMENT.md)
- [Binary targets and release procedure](docs/RELEASE_POLICY.md)
- [Changelog](CHANGELOG.md)
- [Gate-controlled junctions](docs/gate_junctions.md) and [noise sources](docs/noise_sources.md)

## Changelog

See [CHANGELOG.md](CHANGELOG.md) for the full list of recent changes.

### v3.1.0

- Added `BETA_C` for `RTYPE=0` junctions, capacitor initial voltages and quadratic nonlinear inductors.
- Corrected voltage-mode mutual-inductor history ordering.
- C++ applications must rebuild with matching 3.1 headers and libraries; the shared-library ABI is now 4.
- See the [release notes](docs/releases/v3.1.0.md) for syntax, examples and model limits.

### v3.0.0
- Added gate-controlled junctions, power-law and flux noise sources.
- Added circuit parameter sweeps and model IV timing controls.
- Fixed subcircuit parameters, phase accumulation, startup and noise calculations.
- Updated the C++ library, builds, plotting scripts and documentation.
- See [CHANGELOG.md](CHANGELOG.md) for details.

### v2.7
- Added ability to specify seed for RNG through `.option seed=` command.
- Current run seed can be shown using verbose command.
- Added piece-wise sinusoidal (PWS) syntax to syntax guide documentation.
- Expanded sinusoid parameters to include phase offset and number of cycles. Now allows non-continuous sinusoid.
- Collection of bug fixes, code & code cleanup.
- Cleaned up warnings during compilation.

### v2.6.10
- Fixed a bug resulting in sub optimal performance in the custom function.

### v2.6.9
- Fixed a bug resulting in bad optional access when shorting transmission line components.

### v2.6.8
- Add a fix to warn of subcircuit redefenitions. Redefintions now overwrite the previous definition.
- Add a fix when parameters are used in subcircuits but defined within the global scope.

### v2.6.7
- Added ability to parameterize time points specified for `.tran` and `pwl` commands.

### v2.6.6
- Fixed a bug in noise source generation when noise step is less than or equal to the simulation step.
- Reduced aggressiveness of timestep scale down when close to transmission line step delay size. Now only scales down if TX delay is less than 1 step (previously 4)
- Added output dimensions option to josim-plot script when writing directly to PDF, SVG, EPS, etc.

### v2.6.5
- Updated the CPR specification in the JJ model to allow multiple simulataneous harmonics.
- Added a Notepad++ UDL syntax highlighting script to the scripts folder.

### v2.6.4
- Added the ability to specify CPR in the JJ model to enable non-sinusoidal CPRs needed for pi-junctions.

### v2.6.3
- Fixed a bug where Windows and CentOS parameters do not coincide. Issue was due to expression substitution.

### v2.6.2
- Fixed sp_generator.py having invalid tab spacing
- Fixed Area= and Ic= JJ parameters not producing the same result for the same critical current

### v2.6.1
- Fixed an issue with custom waveform where it wasn't reading from the file properly
- Added spline method for cubic interpolation of custom waveform
- Moved entire codebase to 64bit integers to allow larger/longer simulations
- Fixed parameters
- Fixed transmission line integer step delay rounding issue that caused an error build up

### v2.6
- Full Johnson-Nyquist temperature noise for Resistors and Resistive branch of RCSJ model
- Phi-junction model with verified Pi junction results
- Various bug fixes and code clean up

### v2.5.8
- Updated KLU to a 64-bit version capable of handling non-zero count larger than the maximum value of a 32-bit integer.
- Included SuperLU 64-bit that can be activated using the *-x 1* switch (default 0 for KLU).
- Bug fixes to pulse command.

### v2.5.7
- Fixed an issue with comparison of double values for small numbers between various compilers.

### v2.5.6
- Fixed a initial values when converting between phase and voltage when simulation output does not start at 0.

### v2.5.5
- Fixed a bug in output conversion when plotting voltage in a phase simulation and vice versa.

### v2.5.4
- Fixed comparison function for GCC interpretation of double values

### v2.5.3
- Fixed an issue with the pulse command producing incorrect pulses
- Fixed an issue where timesteps smaller than 10fs were causing out-of-range issues
- Various other bug fixes

### v2.5.2
- Fixed a major issue with relative paths not being correctly evaluated causing files to not be found even though the correct path was specified.

### v2.5.1 - 18/05/2021
- Added .spread command. See documentation for more details.
- Added .file command. See documentation for more detauls.
- Added .iv command. See documentation for more details.
- Fixed a bug where .neb value was not being read properly
- Fixed a bug where pulse source type was outputting incorrect number of pulses.
- Fixed a bug where custom waveform was not allowing cubic interpolation method.
- Code cleanup.

### v2.5 - 05/03/2021
- Phase mode is now the standard analysis mode. Produces the exact same results as voltage.
- Trapezoidal method has been replaced by superior 2nd order Gear method.
- JoSIM now internally determines the convention. (-c option removed)
- New progress indicators added. Spawns a seperate non blocking thread.
- New verbose modes. 1: Circuit statistics. 2: 1 + Parameters and evaluated values. 3: 2 + Complete expanded netlist.
- New DC source type. I.e. V01 1 0 DC 5V
- JJ has new IC= parameters that supersedes AREA= but ultimately performs similar model parameter scaling.
- Fixed NOISE source type to have syntax NOISE(AMP TD TSTEP)
- New '.temp' and '.neb' commands for noise thermal noise analysis
- Transient simulation command now allows PRSTART and PRSTEP commands. .tran TSTEP TSTOP PRSTART PSTEP
- Various memory improvements and overall speed-up
- Reduced output file size.
- Rewrote documentation: [JoSIM Documentation](https://joeydelp.github.io/JoSIM)
- Various bug fixes

### v2.4.1 - 09/03/2020
- Fixed an issue where "GND" was not recognized as ground, creating a new node causing matrix singularity.
- Fixed an issue with multiport devices (TX, CCCS, CCVS, VCCS, VCVS) not adding the 3rd and 4th node to the node map.
- Fixed an issue with multiport devices not expanding properly if part of subcircuits.
- Various other bug fixes

### v2.4 - 07/02/2020
- Complete rewrite of core internals
- Modularization of each component allowing easier implementation of integration methods
- Error reporting major improvment. Less random exits with no warnings. Better exits.
- Focus on object orientation for improved library access
- Speed up of matrix creation algorithm
- Improvements to output format
- Inclusion of '.include' control card
- Capability to read from standard in using '-i' command
- Various bug fixes

### v2.3 - 10/05/2019
- Major changes to JoSIM internal engine
- Removal of plotting engines in favor of external tools such as Python
- Introduction of pyJoSIM and libjosim packages
- Immense speed-up of internals
- Various bug fixes

### v2.2 - 12/02/2019
- Major rewrite of most of JoSIM code to accommodate library creation for use in C++ and Python
- Implementation of a phase source for use in phase-mode simulation

### v2.1 - 16/01/2019
- Inclusion of the Haberkorn junction current which allows for user switching between ballistic and normal electron tunneling
- Various bug fixes

### v2.0 - 10/10/2018
- New analysis method that allows Modified Nodal Phase Analysis (see ReadMe)
- Major memory improvement by not creating intermediate A matrix
- Various bug fixes

### v1.3 - 28/07/2018
- Addition of mutual inductance with the netlist label **K**
- Addition of the sinusoidal source (Voltage and Current)
- Various bug fixes
- AQFP now works

### v1.2 - 17/07/2018
- New Release brings RType=1 to the RCSJ model of the Josephson Junction.
- Various bugs have been fixed. 
- Data structures have been majorly altered.
- Other changes and fixes

### v1.1 - 04/06/2018
- Ability to change between plotting libraries (NONE, FLTK or Matplotlib [Default])
- Major bug fixes
- JoSIM now supports WRSpice syntax (mostly)
- Parameterization of component values with expression parsing
- Code cleanup and commenting

### v1.0 - 03/05/2018
- Initial release of JoSIM
- Default FLTK plotting engine
- Replaces JSIM as default simulator
