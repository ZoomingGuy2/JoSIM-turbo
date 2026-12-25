# JoSIM Turbo
### Superconducting circuit simulator

JoSIM Turbo is an independently maintained performance-focused derivative of
[JoSIM](https://github.com/JoeyDelp/JoSIM), originally developed by Johannes
Delport. This project is based on upstream commit
[`febd56f`](https://github.com/JoeyDelp/JoSIM/commit/febd56f6fc97773c14d6ff02267cb6d9c851bbb4)
and retains the upstream history and [MIT license](LICENSE).

## Install

Download the archive for your platform from the
[v0.0.4 release](https://github.com/ZoomingGuy2/JoSIM-turbo/releases/tag/v0.0.4).
There is no installer to run. Each archive contains `bin/josim-cli`, the optional
`josim-worker` helper, documentation, development headers/libraries, and a
`MANIFEST.json`. Every archive also has a matching `.sha256` file.

The Windows and macOS builders statically link jemalloc, so their CLI remains a
single self-contained executable. The Linux packages bundle jemalloc as
`lib/libjemalloc.so.2` and use an executable-relative library path; keep `bin/`
and `lib/` together, or install both files as shown below.

### Windows (x64)

1. Download
   [JoSIM-v0.0.4-windows-x64.zip](https://github.com/ZoomingGuy2/JoSIM-turbo/releases/download/v0.0.4/JoSIM-v0.0.4-windows-x64.zip).
2. Extract the ZIP.
3. In PowerShell, from the extracted directory, run:

   ```powershell
   .\bin\josim-cli.exe --version
   .\bin\josim-cli.exe -m -V 1 -o output.csv your-circuit.cir
   ```

For normal use, `bin\josim-cli.exe` is the only file you need. It is a single
self-contained executable with no extra DLLs or Visual C++ runtime to install.
To run it from any terminal, copy it to a folder on your user `PATH` (for
example `%LOCALAPPDATA%\Programs\JoSIM`) and add that folder to `PATH`.
`josim-worker.exe` is optional; it is only needed if you use the persistent
local trial-worker interface. If SmartScreen warns about the downloaded
executable, choose **More info → Run anyway**.

### macOS

Choose the archive for your Mac:

- **Apple Silicon:** [JoSIM-v0.0.4-macos-arm64.tar.gz](https://github.com/ZoomingGuy2/JoSIM-turbo/releases/download/v0.0.4/JoSIM-v0.0.4-macos-arm64.tar.gz)
- **Intel:** [JoSIM-v0.0.4-macos-x86_64.tar.gz](https://github.com/ZoomingGuy2/JoSIM-turbo/releases/download/v0.0.4/JoSIM-v0.0.4-macos-x86_64.tar.gz)

Extract it and try the binary:

```sh
tar -xzf JoSIM-v0.0.4-macos-arm64.tar.gz   # or the x86_64 archive
./bin/josim-cli --version
```

To make `josim-cli` available system-wide:

```sh
sudo install -m 0755 bin/josim-cli /usr/local/bin/josim-cli
```

Only `josim-cli` is needed for normal runs. `josim-worker` is the optional
persistent-worker helper. If macOS refuses to run the downloaded binary because
it cannot verify the developer, clear its quarantine attribute:

```sh
xattr -dr com.apple.quarantine bin/josim-cli
```

### Linux

Choose `JoSIM-v0.0.4-linux-x64-rhel6.tar.gz` for x86_64 or
`JoSIM-v0.0.4-linux-arm64-rhel7.tar.gz` for AArch64 from the
[release page](https://github.com/ZoomingGuy2/JoSIM-turbo/releases/tag/v0.0.4),
then extract and run from the archive, or install both CLI and allocator:

```sh
tar -xzf JoSIM-v0.0.4-linux-x64-rhel6.tar.gz
./bin/josim-cli --version
sudo install -m 0755 bin/josim-cli /usr/local/bin/josim-cli
sudo install -m 0644 lib/libjemalloc.so.2 /usr/local/lib/libjemalloc.so.2
```

The Linux archive's RPATH resolves `libjemalloc.so.2` from `../lib` relative to
`bin/josim-cli`, so installing both files into `/usr/local/bin` and
`/usr/local/lib` preserves the layout.

## Features

- **Circuits solved in advance (default).** Cut a phase-mode circuit into small
  domains and solve their linear equations once, before the run starts. A step
  then multiplies small dense matrices in AVX2 packets and solves a small tree of
  equations between the domains. Identical domains share their matrices and run
  side by side, and parts of the circuit that have come to rest are skipped until
  something reaches them. The integration method, the junction model and the
  random numbers of the thermal noise are unchanged. `-b`/`--blocks` selects the
  previous block solver, described in the next points, which also takes over by
  itself for circuits this one does not cover. See
  [runtime and memory](docs/performance.md#domain-solver) for what it covers and
  what it gains.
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
  store it in a bounded delay buffer. The default build links jemalloc and
  keeps a short dirty-page decay so freed pages are returned promptly.
  Configure with `-DJOSIM_USE_JEMALLOC=OFF` for the system allocator. Use flat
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
  solver state before formatting. The default build uses jemalloc when available
  with bounded page decay; the system allocator remains available with
  `-DJOSIM_USE_JEMALLOC=OFF`. See [Memory wins](#memory-wins).
- **Optional independent-block workers.** Run disconnected equation blocks
  with worker-local state and no per-timestep synchronization. Schedule larger
  blocks first. The CLI defaults to one worker, and `--threads` together with
  `--blocks` enables independent-block parallelism.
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
for a smaller footprint. In the benchmarks below, the small-circuit fast paths
differ by at most `1e-10` V and `1e-13` A; the full 32-bit AQFP reduced path has
a larger current error, shown in its row. The MUX power traces are byte-identical.
Use `-A`/`--accuracy` when physical fractional
line delays matter more than compatibility with stock rounding; see
[Accuracy](#accuracy).

Public speed comparisons use an original, unmodified JoSIM release on the same
machine, with the same netlist, requested timestep, output grid, worker count,
and random seed where applicable. We measure end-to-end time, including parsing
and CSV writing, and check the effective timestep and maximum absolute trace
error. The [benchmark results](docs/performance.md#measured-results) report
runtime and maximum absolute trace error for the reference suite.

The benchmark and memory tables below are the 0.0.3 reference-suite
measurements. The [0.0.4 release notes](docs/releases/v0.0.4.md) report paired
0.0.4 improvements against that release, and the
[domain solver](docs/performance.md#domain-solver) section compares the current
default with 0.0.4.

## Benchmarks

Single-core end-to-end runtime, including CSV output, on an Intel Core i9-12900K.
The Turbo figures below use the default build: GCC 16.2.1, Release, jemalloc
with a 50 ms dirty-page decay, no PGO.

| Circuit | Technology | Original JoSIM 3.1.0 | JoSIM Turbo | Speedup | Max absolute error |
|---|---|---:|---:|---:|---:|
| 1,060-junction MUX testbench | PCL | 7.005 s | 0.445 s | 15.74× | byte-identical |
| 8-bit Kogge–Stone adder | PCL | 195.201 s | 13.179 s | 14.81× | 1 × 10⁻¹⁰ V |
| [4-bit Kogge–Stone adder](test/ex_ksa4bit.cir) | RSFQ | 2.610 s | 0.286 s | 9.12× | 1 × 10⁻¹² V |
| [JTL string](test/ex_jtl_string.cir) | RSFQ-style | 4.700 s | 0.444 s | 10.58× | 1 × 10⁻¹⁶ V |
| [gen_pp_ipht](test/ex_gen_pp_ipht.cir) | RSFQ-style | 5.762 s | 0.627 s | 9.18× | 1 × 10⁻¹² V |
| 5,672-junction MAC MCM | RSFQ | 58.438 s | 5.443 s | 10.74× | 1 × 10⁻¹³ V |
| 32-bit AQFP KSA, 3.587 ns (reduced) | AQFP | 723.883 s | 77.911 s | 9.29× | 3.70 × 10⁻⁶ A |

Unless noted, this table uses the default rounded transmission-line delays and
the reduced path.

The 8-bit PCL adder result uses the voltage-output validation deck. Both
simulators ran the full 13.162 ns transient with a 0.02 ps effective timestep
and a 0.1 ps output grid; 128 of 2,105,920 values differed. Its stock figure is
one archived run and its Turbo figure is the median of three current runs.

The other circuits use paired end-to-end runs on logical CPU 0, with one Turbo
worker and the same requested timestep and output grid for both binaries. The
full AQFP stock baseline is an archived single run; its Turbo figure is the
median of three current runs. Where runs were repeated, the table reports
medians. The measured Turbo build uses GCC 16.2.1 in Release mode with the
default jemalloc allocator, a 50 ms dirty-page decay and no PGO; `-ffp-contract=off` keeps the scalar
reference path's floating-point operations stock-matching. This is the same
build used for the [memory benchmark](#memory-wins). See the
[benchmark methodology](docs/performance.md#measured-results) for repeat counts,
solver sizes, row counts, and the full-AQFP baseline.

The full 3.587 ns AQFP KSA reduced path has a maximum current error of
3.70 × 10⁻⁶ A on this deck. Its stock baseline and memory comparison are in
the next section.

## Memory wins

Peak resident memory is measured end to end, including parsing, the transient,
and output conversion, with the official JoSIM 3.1.0 Linux x86-64 binary and
this checkout's default build (jemalloc with bounded page decay, one Turbo
worker, `-m -V 1`). Rows are paired stock/Turbo runs on one logical CPU, using medians of three
repetitions unless noted. RSS is `ru_maxrss` in MiB from `wait4`; the speedup is
from the same runs. The 8-bit KSA rows use the voltage-output validation deck;
stock there is one archived run and Turbo is the median of three. The full AQFP
stock figures are one archived run because stock peaks near 26 GiB there.

| Circuit | Stock RSS | Turbo RSS | RSS reduction | End-to-end speedup | Accuracy vs stock |
|---|---:|---:|---:|---:|---|
| 1,060-junction MUX testbench | 36.68 MiB | 23.97 MiB | 34.6% | 15.74× | byte-identical |
| 8-bit PCL Kogge–Stone adder | 140.86 MiB | 103.64 MiB | 26.4% | 14.81× | 1 × 10⁻¹⁰ V |
| [4-bit Kogge–Stone adder](test/ex_ksa4bit.cir) | 65.05 MiB | 29.98 MiB | 53.9% | 9.12× | 1 × 10⁻¹² V |
| [JTL string](test/ex_jtl_string.cir) | 47.42 MiB | 30.60 MiB | 35.5% | 10.58× | 1 × 10⁻¹⁶ V |
| [gen_pp_ipht](test/ex_gen_pp_ipht.cir) | 86.81 MiB | 46.89 MiB | 46.0% | 9.18× | 1 × 10⁻¹² V |
| 5,672-junction MAC MCM | 139.27 MiB | 68.12 MiB | 51.1% | 10.74× | 1 × 10⁻¹³ V |
| 32-bit AQFP KSA, 3.587 ns (reduced)* | 26,546.96 MiB | 253.77 MiB | 99.0% | 9.29× | 3.70 × 10⁻⁶ A |

\* The full-AQFP reduction is dominated by stock JoSIM retaining unrequested
internal histories for all 7,517 ideal transmission lines; stock keeps roughly
30,000 line histories at 114,796 samples, or about 26 GiB. The CLI block runtime
keeps only requested traces and bounded delay buffers, so this is primarily
stock JoSIM's unoptimized handling of ideal transmission lines, not the new
compact component-storage changes. The full 3.587 ns AQFP stock run took
723.883 s and peaked at 27,184,084 KiB; Turbo used the default reduced path and
took 77.911 s (median of three). Its maximum current error on this deck is
3.70 × 10⁻⁶ A. The other benchmarked circuits have 0–241 transmission lines,
so their peaks are dominated by requested histories and solver/component storage
instead. The AQFP KSA stock peak is a single archived run because rerunning it
requires about 26 GiB of RAM. The MUX output remained byte-identical. All 43
CTest targets pass, including the noise regressions. The full measurement data
and the reproduction harness are in [benchmarks/memory](benchmarks/memory/README.md).

Where the savings come from:

- **Unrequested transmission-line histories are dropped.** The CLI block
  runtime sets `retainLineHistories=false`, keeping requested traces and
  bounded delay buffers rather than every line's internal port/current history.
  Stock retains those histories for all lines. This is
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
- **The default allocator is jemalloc.** The CLI and worker set a 50 ms
  dirty-page decay and zero muzzy decay, keeping jemalloc's allocation speed
  while returning freed pages instead of retaining them. The system allocator
  remains available with `-DJOSIM_USE_JEMALLOC=OFF`.

Since this table was measured, the CLI also stopped keeping internal samples that
the output file does not need, so a coarser `.PRINT` grid now reduces the memory
of the run itself; see [runtime and memory](docs/performance.md).

## Accuracy

By default, each lossless transmission-line delay is rounded to the nearest
internal timestep. This preserves compatibility with stock JoSIM and keeps the
fast reduced path used for ordinary runs. `-A`/`--accuracy` (alias
`--accurate-delays`) uses the exact fractional delay instead: delays of one
timestep or more interpolate accepted port history, and sub-step delays include
the current-sample contribution implicitly. Delays that are already integer
multiples of the timestep use the same arithmetic in either mode.

The accuracy test is a [four-junction AQFP Sum 11 output-buffer
testbench](benchmarks/accuracy/README.md). It is a deliberately small extraction
from the much larger AQFP Sum 11 simulation: the extracted circuit preserves
the point that produced the largest current error when transmission-line delays
were rounded in the full run. Testing that worst case against a WRspice
physical-delay reference captures the largest observed line-rounding error
without simulating the full deck. At 3339 ps:

| Mode | Current at 3339 ps (µA) | Absolute error vs WRspice (µA) | RMS 3333–3344 ps (µA) | Descending crossing (ps) |
|---|---:|---:|---:|---:|
| Rounded (default) | 2.952230 | 0.362265 | 0.969390 | 3339.7449 |
| Fractional (`-A` / `--accuracy`) | 3.131098 | 0.183397 | 0.119333 | 3339.9759 |
| WRspice physical delay | 3.314495 | 0 | 0 | 3340.0254 |

The rounded row uses the default solver with rounded delays; the WRspice row
uses the original fractional line delays. The testbench, reference data, and
runner are in `benchmarks/accuracy`, and CTest runs the check as
`regression::accuracy`.

With rounded delays this testbench decides by a hair. Changing one source by one
part in 10¹³ moves the current at 3339 ps by several µA with every solver, and so
do another solver or math library. The rounded row is therefore one of many
possible outcomes. The fractional result does not react to such changes.

Direct runs use:

```sh
josim-cli -m -o rounded.csv benchmarks/accuracy/near_time_dense.cir
josim-cli -m -A -o accurate.csv benchmarks/accuracy/near_time_dense.cir
```

Reproduce the table with:

```sh
python3 benchmarks/accuracy/run_accuracy.py build/dev/josim-cli
```

Accuracy mode is off by default because it can be much slower on circuits with
many lines. A circuit with a line delay that is not a multiple of the timestep
runs on the previous block solver, and lines shorter than a timestep also change
its reduced matrix.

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

The default build links jemalloc when available and tunes its page decay for
lower peak RSS. Configure with `-DJOSIM_USE_JEMALLOC=OFF` to use the system
allocator; numerical results are unchanged.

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
