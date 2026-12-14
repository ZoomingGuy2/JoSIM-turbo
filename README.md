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
- **Faster sparse solves.** Use scaled sparse LDLᵀ with residual checks and
  KLU fallback. Reuse KLU symbolic analysis for matching sparsity patterns and
  reuse the pivot order when refactorization passes numerical checks.
  Fill-reducing ordering and graph separators expose independent rows in
  narrow circuits. Both scalar and SIMD solves combine right-hand-side projection
  and diagonal scaling in solver order.
- **Single-core timestep kernels.** Compact device records stamp into
  solver-local buffers. Runtime-dispatched AVX2 batches junction updates and
  sine evaluation, resistor and shunt updates, sparse triangular sweeps,
  projection, reconstruction, and finite-value checks. Precompute timestep
  coefficients, share compatible junction and shunt histories, and defer
  diagnostic history updates until the final steps.
- **Less setup and source work.** Index scoped junction models, patch sparse
  matrix coefficients at known offsets, and reuse nonlinear-solve buffers.
  Precompute current-source injection locations, share source evaluations within
  each step, track piecewise waveform intervals with cursors, and retain settled
  bias stamps. Compute each outgoing transmission-line wave once and store it
  in a bounded delay buffer.
- **Faster thermal-noise runs.** Reuse noise interpolation calculations and
  run eligible single-block junction and resistor thermal noise through the
  compact device path. Preserve seeded draw order and the junction’s
  conductance-dependent noise amplitude during switching.
- **Optional independent-block workers.** Run disconnected equation blocks
  with worker-local state and no per-timestep synchronization. Schedule larger
  blocks first. The CLI defaults to one worker, and `--threads` enables
  independent-block parallelism.
- **Less waveform and trial overhead.** Preallocate waveform storage, retain
  the histories needed for requested traces, and buffer CSV and DAT formatting.
  The persistent `josim-worker` reuses parsed, expanded netlist templates for
  compatible numeric sweeps and returns phase events directly, saving process
  launches, repeated netlist expansion, and CSV round trips.

See [runtime and memory](docs/performance.md) for eligibility and measured results.

## Performance goal

JoSIM Turbo aims to run the same transient simulation faster while preserving its
CSV output byte for byte. The acceptance criterion covers the entire file,
including trace labels and order, sample timestamps, and numerical formatting.
That makes a faster build usable in workflows that compare waveforms directly
or rely on stable reference outputs.

Public speed comparisons use an original, unmodified JoSIM release on the same
machine, with the same netlist, requested timestep, output grid, worker count,
and random seed where applicable. We measure end-to-end time, including parsing
and CSV writing, and check the effective timestep and file equality. The
[benchmark results](docs/performance.md#measured-results) report runtime and
maximum absolute voltage error for each workload.

## Benchmarks

Single-core end-to-end runtime, including CSV output, on an Intel Core i9-12900K.

| Circuit | Technology | Original JoSIM 3.1.0 | JoSIM Turbo | Speedup | Max voltage error |
|---|---|---:|---:|---:|---:|
| 1,060-junction MUX testbench | PCL | 7.03 s | 0.741 s | 9.49× | 1 × 10⁻¹⁶ V |
| 5,672-junction MAC MCM | RSFQ | 58.02 s | 9.06 s | 6.41× | 1 × 10⁻¹³ V |
| [4-bit Kogge–Stone adder](test/ex_ksa4bit.cir) | RSFQ | 2.60 s | 0.486 s | 5.35× | 1 × 10⁻¹² V |
| [JTL string](test/ex_jtl_string.cir) | RSFQ-style | 4.70 s | 0.712 s | 6.60× | 1 × 10⁻¹⁶ V |

See the [standalone example benchmarks](docs/performance.md#standalone-example-benchmarks) for circuit transients taking at least 100 ms on original JoSIM and the [benchmark methodology](docs/performance.md#measured-results).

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
