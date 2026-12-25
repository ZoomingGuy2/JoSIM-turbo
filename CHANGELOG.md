# Changelog

## Unreleased

- New default solver for phase-mode circuits. It cuts the network into small
  domains and solves their linear equations once, before the run starts. A step
  then multiplies small dense matrices and solves a small tree of equations
  between the domains. Identical domains share their matrices and run four at a
  time (AVX2), and domains that have come to rest are skipped until something
  reaches them. The equations are the same as before: BDF2 with the junction
  phase predicted from the previous steps.
- Whole runs on one core of an i9-12900K are 16.2× faster than 0.0.4 on a noisy
  2,657-junction testbench with 9.1 million steps, 13.9× on a 112-junction
  testbench, 5.9× on the JTL string, 4.2× on the 500 ps AQFP deck, 3.5× on
  `gen_pp_ipht`, 2.9× on MAC MCM, 2.3× on the 4-bit KSA, 2.2× on the 8-bit KSA
  and 2.0× on the MUX. Dense meshes of junctions gain little. On the reference
  decks the output stays within 1 × 10⁻¹² of stock JoSIM; see
  [runtime and memory](docs/performance.md#domain-solver).
- `-b`/`--blocks` selects the previous solver, which also takes over by itself
  for circuits the new one does not cover; `-V 1` names the reason. Apart from
  the fixes below its output is byte-identical to 0.0.4. `-j`/`--threads`
  applies to this solver only.
- What is printed, how often and for how long no longer influences the waveforms.
  With the same timestep and noise seed, two runs of a circuit agree in every bit
  of every value that both of them record, so an extra probe is harmless even in
  circuits that decide by a hair. This holds for the new solver only.
- The CLI keeps only the samples that the output file needs. The 9.1-million-step
  testbench peaks at 584 MB instead of 6.6 GB.
- A seed gives the same thermal noise as before, but not the same rounding.
  Circuits that decide by a hair can therefore decide a few cases differently
  than with 0.0.4, just as 0.0.4 does when a component changes by one part in
  10¹³. Use `-b` to repeat an earlier run exactly.
- A line shorter than the timestep no longer makes the set-up start again for
  every halving of the step. Raw files and terminal output are written about as
  fast as CSV files, with the same characters as before.
- Fixed wrong printed currents of coupled inductors. When a printed coil was
  coupled to one that was not printed, and that one to a third, its current was
  wrong in most samples. Voltages, phases and the simulation itself were not
  affected. All earlier Turbo releases have this error; stock JoSIM does not.
- Fixed a capacitor in a subcircuit that was merged with a parallel one, and
  could then not be printed, when it was requested with `.` as the separator.
- Fixed "Non-finite solution" in reference mode on some large circuits. KLU's
  default pivot threshold can let the factors grow without bound; they are now
  checked and, if necessary, computed again with stricter pivoting.
- The shared library ABI is now version 13. Rebuild C++ consumers against these
  headers. The library keeps the previous solver unless
  `SimulationOptions::domains` is set.

## 0.0.4

- Reduced SIMD device-packet state. Junction, resistor, capacitor and
  voltage-source packets no longer carry final-five-step diagnostic history;
  those steps run through the scalar kernels.
- Shared static junction model data across packets. Grouping junctions by model
  and restoring original junction locality reduced the hot junction packet from
  960 to 352 bytes.
- Matched scalar fallback retry-state commit rules and voltage-recurrence
  rounding to the vector kernels, preserving retry behavior and accuracy.
- Paired single-core measurements against 0.0.3 show 1.12× on MAC MCM, 1.17× on
  the 4-bit KSA, 1.16× on the JTL string, 1.10× on `gen_pp_ipht`, 1.04× on the
  full 3.587 ns AQFP KSA reduced path and 1.05× on its 500 ps deck. The MUX is
  unchanged within run-to-run variation and the 8-bit KSA is about 1.5–2%
  slower in those paired runs. All 43 CTest targets pass, and MAC MCM and full
  AQFP outputs are bit-identical to 0.0.3.
- Clarified the accuracy documentation, including why the four-junction AQFP
  Sum 11 testbench is used to expose the worst line-rounding error from the
  larger simulation and why the rounded row depends on the platform math
  library. The accuracy regression now accepts that rounded-edge variation
  while still requiring fractional mode to reduce the error.

## 0.0.3

- Restored jemalloc as the default allocator for maximum speed. The CLI and
  worker use a 50 ms dirty-page decay and zero muzzy decay so freed pages are
  returned promptly instead of inflating peak RSS. Configure with
  `-DJOSIM_USE_JEMALLOC=OFF` to use the system allocator; arithmetic and output
  values are unchanged.
- Release packages now ship jemalloc themselves: Linux bundles
  `lib/libjemalloc.so.2` beside the executable, while the macOS and Windows
  packages link jemalloc statically.
- Refreshed the runtime and memory benchmarks with the default jemalloc build.
  Peak RSS is 34.6% lower on the MUX, 26.4% lower on the 8-bit KSA, 53.9% lower
  on the 4-bit KSA, 35.5% lower on the JTL string, 46.0% lower on gen_pp_ipht,
  51.1% lower on MAC MCM, and 99.0% lower on the full 3.587 ns AQFP KSA reduced
  path. End-to-end speedups are 9.12–15.74× on the small reduced-path cases and
  9.29× on full AQFP. The full-AQFP memory reduction remains dominated by stock
  JoSIM retaining unrequested ideal-transmission-line histories.

## 0.0.2

- Reduced peak memory without changing floating-point arithmetic or output
  semantics. Colored-noise state and per-component thermal/IC noise functions
  are stored out of line; subcircuit node-name strings, whole-circuit sanity
  copies, and cold parse-time netlist data are avoided or released; generic
  devices and setup metadata are released once block state owns their data;
  solver, matrix, and consumed output histories are freed as soon as they are
  no longer needed. Retry-only netlist data is dropped during the transient and
  reparsed on demand by the CLI. Result histories use pointer-sized handles,
  transient graph maps use 32-bit indices, and state arrays reserve exact
  capacities. The CLI now frees history after output conversion; library
  callers can opt in with the `Output(..., true)` overload.
- The default build uses the system allocator; jemalloc remains available with
  `-DJOSIM_USE_JEMALLOC=ON` for speed-first builds.
- The shared library ABI is now version 12 because the component and waveform
  layouts changed. Rebuild C++ consumers against these headers.
- Added the peak-RSS benchmark in `benchmarks/memory` and documented the
  memory goal, tricks, accuracy and stock comparisons in the README. Measured
  peak RSS is 38.3% lower on the MUX, 27.0% lower on the 8-bit KSA, 50.9% lower
  on the 4-bit KSA, 42.1% lower on the JTL string, 48.5% lower on gen_pp_ipht,
  50.5% lower on MAC MCM, and 99.0% lower on the full 3.587 ns AQFP KSA reduced
  path. The full-AQFP figure is dominated by stock JoSIM retaining unrequested
  histories for its 7,517 ideal transmission lines, not by the new compact
  component-storage changes. Runtime remains 8.8–15.5× faster than stock on the
  small reduced-path cases and 9.34× on full AQFP. The 500 ps AQFP prefix was
  removed from the benchmark set in favor of the full transient.


## 0.0.1-alpha.1

- Added an optimized runtime for eligible phase-mode circuits, including
  driven-inductor and nodal reduction, independent blocks, sparse LDLᵀ sweeps,
  SIMD junction updates, and packed numerical checks.
- Added a persistent local trial worker for compatible callers and buffered
  CSV/DAT formatting on toolchains with floating-point `std::to_chars`.
- Preserved seeded thermal-noise draw order in the optimized single-block path.
- Added coupled-inductor Schur reduction with automatic selection for all
  positive stop times and `-r`/`--reference` for the full scalar path. A finite
  `coupledReductionHorizon` remains configurable.
- Added compact AVX2 transform packets with unrolled projection/reconstruction,
  padded sparse sweep groups, vectorized capacitor and voltage-source stamping,
  cold-history trimming, and deterministic parallel-capacitor merging.
- Eliminated runtime reconstruction of lossless transmission-line port currents
  and voltage-source phase histories by advancing those histories locally from
  solved node phases. On reduced blocks junction voltages are derived from
  phase history; blocks that solve the full system retain the solved
  junction-voltage state so long compact trajectories stay stock-matching.
  Requested traces and full-state residual checks still recover the complete
  state.
- Added optional physical transmission-line delays: `-A`/`--accuracy` (alias
  `--accurate-delays`) interpolates fractional delays and treats sub-step delays
  implicitly, while the default still rounds delays to the timestep for legacy
  compatibility. Added the AQFP Sum 11 accuracy benchmark and its regression
  test.
- Added component-aware separator ordering for large coupled systems, flat
  sorted sparse reduction and affine-expression storage, output-certified direct
  reconstruction, pruned affine compilation with numeric full-state replay and
  an overflow guard for unobserved variables, fast paths for bare numeric
  parameter literals and `CUS(...)` paths, in-place component construction, and
  exact capacity reservations.
- Added regex-free whitespace parsing and optional jemalloc linking for lower
  setup allocation overhead. Updated benchmark documentation with the latest
  six-circuit results and the full AQFP stock/reference comparison.
- The final six-circuit medians are 9.18×–15.86× stock with maximum trace error
  at or below 1 × 10⁻¹² V (1 × 10⁻¹³ A for AQFP current). The stock-matching
  full AQFP reference path (`-r`) is 1.27× and byte-identical.
- The shared library on this branch uses ABI version 11. Rebuild C++ consumers
  against the matching headers and library.

- Extended capacitor `IC=` initialization to phase sources and all four linear
  controlled sources (`E`, `F`, `G`, `H`) in both analysis modes. Initial source
  constraints, derivatives and phase offsets now supply consistent histories,
  including after timestep restarts. Inconsistent or underdetermined states
  produce an error. See the [initial-state guide](docs/model_limits.md#capacitor-voltage).

## 3.1.0

- Added `BETA_C` model input for `RTYPE=0` junctions. It calculates RN from the
  nominal Stewart–McCumber parameter, Ic and C. See the
  [damping guide](docs/model_limits.md#beta-c) for requirements and examples.
- Added capacitor `IC=` for `.TRAN ... DST`, with consistent initial voltages,
  currents and histories in both analysis modes and after timestep restarts.
  Phase sources and controlled sources are not yet supported in these IC runs.
  See the [initial-state guide](docs/model_limits.md#capacitor-voltage).
- Corrected voltage-mode mutual-inductor history ordering so coupled branches
  use the same preceding current samples.
- Added quadratic nonlinear inductors with `ALPHA=`, using differential
  `Ld(I)=L0*(1+ALPHA*I^2)`. Both modes solve the corresponding flux law, including
  reciprocal constant mutual coupling, with bounded Newton correction and
  timestep retries. See the [inductor guide](docs/model_limits.md#nonlinear-inductance).
- Capacitor initialization and nonlinear inductors change public C++ component
  layouts. Rebuild applications with matching 3.1 headers and libraries. Shared
  libraries use ABI version 4.

## 3.0.0

This release adds gate-controlled junctions, additional noise sources and
parameter-sweep tools, along with fixes to phase accumulation, startup and
subcircuit handling. C++ applications must be rebuilt with matching 3.0 headers
and libraries. See [updating to 3.0](docs/compatibility.md).

### Added

- Gate-controlled Josephson junctions using `GC=node` and `GWIDTH`, with gate
  voltage interpreted in volts in both analysis modes.
- Power-law noise, flux noise and fractional critical-current fluctuations.
  The [noise guide](docs/noise_sources.md) describes their units and bandwidth.
- Model-IV controls `STEP`/`ISTEP`, `TSTEP`, `TSTOP` and `TSTART` for current
  increments, simulation duration and averaging windows. `GTJJ` sets gate bias.
- A circuit-sweep helper for independent parameter points and complete-circuit
  IV curves. Each point runs in a separate simulator process.
- Named subcircuit parameters with header defaults, per-instance overrides,
  nested scopes and local junction models.
- Examples for floating flux lines, SQUID noise, capacitor charging and
  Stewart–McCumber parameter conversion.
- Verbose output showing the effective random seed, final internal timestep
  and computed sample count.

### Fixed

- Corrected accumulating voltage-mode junction phase error caused by differing
  Josephson constants in the matrix and history equations (#91).
- Corrected junction and phase-source histories during startup, including phase
  integration and the first voltage samples after startup.
- Noise-source output now contains the samples applied during simulation,
  rather than re-evaluating an advanced random generator at earlier times.
- Corrected white-noise bandwidth normalization for linear interpolation.
  Automatic thermal noise now follows the junction's active resistive slope,
  including the transition region.
- Corrected power-law noise weights and sampled-process normalization. These
  noise fixes change seeded waveforms; see the [migration notes](docs/compatibility.md).
- Seeded repeated runs and timestep retries reset cached Gaussian samples as
  well as random-number engines.
- Model-IV points start with fresh device histories and retain their requested
  bias when a timestep retry rebuilds the testbench.
- Corrected hierarchical pin aliases, ground handling and trace differences.
  Names such as `GNDREF` no longer short to ground; `C()` again aliases current.
- Corrected expression parsing for engineering suffixes, signed exponents,
  unary signs, function powers and `LOG10`. Invalid expressions report errors.
- Corrected custom-waveform timing, interpolation, delayed repetition and
  relative paths. File paths and model-IV output names retain their case.
- Corrected print-grid rounding that produced uneven output intervals for
  integral timestep ratios. Output still uses actual internal samples.
- Validated sine cycle counts, pulse timing, piecewise waveform grids, junction
  model domains and transient sample counts. Invalid inputs fail with a useful
  diagnostic instead of crashing or producing non-finite output.
- Cyclic includes and recursive subcircuits report errors. Output cannot
  overwrite an input netlist, including through a hard-link alias.
- Failed writes and flushes are reported for CSV, DAT, RAW, model-IV files and
  standard output. Non-finite derived traces are rejected before opening files.
- Library failures throw exceptions instead of terminating the host process;
  solver allocations are released after failures and timestep retries.
- Reduced transient-history allocations, per-step copying and progress-worker
  CPU use. Impossible result-storage requests report an error.
- Updated plotting tools for Pandas 3, phase scaling, comparison timestamps and
  image dimensions. HTML and image exports check inputs and output paths.
- Phase-count specifications support nonuniform timestamps, reversals and
  returns toward zero after the requested stability interval.

### Build and distribution

- CMake/CTest 3.21 or newer is required. Builds use C++17 and C11, with pinned
  solver archives and checksum verification.
- Fixed installed CMake dependencies, exported headers, static runtimes and
  filesystem linking on older GNU toolchains. Static and shared libraries are
  supported; CMake packages and Unix shared libraries use major version 3.
- Packages are available for Linux x86_64 and AArch64, Windows x64, and macOS
  Apple Silicon and Intel. Downloads include manifests and SHA-256 checksums.
- Added cross-platform build, library, numerical, documentation and Python-tool
  checks, plus optional sanitizer and LLVM coverage builds.
- Removed inactive SuperLU and OpenMP selections. KLU is the supported solver.
- Retired `ivcurve.py` and `noise_insert.py`. Use the circuit-sweep helper and
  native `.TEMP`/`.NEB` controls respectively.
- Unsupported capacitor `IC=` requests now report an error. See the
  [model guide](docs/model_limits.md) for preparing a charged capacitor.

## 2.7 — 2025-12-19

- Added deterministic noise and component spread through `.option seed=value`.
- Added phase offset and finite cycle counts to sinusoidal sources.
- Documented piecewise sinusoidal sources and corrected waveform handling.
- Updated platform builds and included accumulated bug fixes.
