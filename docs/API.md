# Embedding JoSIM

JoSIM provides a C++17 library. Install it as described in the
[build instructions](DEVELOPMENT.md#install-the-library), then link the CMake
target `josim::josim`:

```cmake
find_package(josim 0.0.4 CONFIG REQUIRED)
add_executable(my_simulator main.cpp)
target_link_libraries(my_simulator PRIVATE josim::josim)
```

Use headers and libraries from the same installation. Applications built for an
earlier ABI, including upstream 3.1, must be rebuilt; applications built against
0.0.3 remain compatible with this 0.0.4 release. Shared libraries use ABI
version 12 in this release (upstream 3.1 uses 4).

## Running a circuit

The command-line entry point in
[src/josim.cpp](https://github.com/ZoomingGuy2/JoSIM-turbo/blob/master/src/josim.cpp)
shows the complete sequence: parse input, expand the main design, identify the
transient settings, create the matrix and run the simulation.

After `Input::parse_input`, call
`input.netlist.expand_maindesign(input.parameters)`. This binds parameters and
models for each subcircuit instance before expanding its children. Local
expressions may depend on instance overrides, so do not evaluate all local
definitions beforehand. To change parameters and expand the circuit again,
start with fresh `Input` and `Netlist` objects.

The no-argument expansion overloads remain available for callers using the
older type-scoped parameter handling. Use the parameter-aware overload for
named instance parameters. The [syntax guide](syntax.md#subcircuits) describes
defaults, overrides and model lookup.

Set finite, positive transient times before constructing a matrix. Directly
constructed models receive the same parameter checks as parsed models. If you
modify the public sparse arrays, keep their dimensions and indices consistent;
normal applications should use `Matrix::create_matrix`.

Capacitor `IC=` also applies to library simulations. Disable settling with
`input.transSim.startup(false)` before creating the matrix; parsed `.TRAN ... DST`
does this automatically. The [initial-state guide](model_limits.md#capacitor-voltage)
describes the supported circuits, including phase and linear controlled sources
in source builds after 3.1.0. Initial-state and nonlinear-inductor storage
change public component layouts; rebuild applications with the updated matching
headers and library. `Inductor::flux(current)` returns self flux, and
`differential_inductance(current)` returns its derivative; mutual linkage is
stored separately in the coupling entries.

## Handling errors

Catch `std::exception` around the complete operation. Parsing, model, solver
and output errors throw with a diagnostic in `what()`. After a failed run,
discard that run's objects and construct a fresh circuit before trying again.
The command-line parsing/help functions still exit the process and should not
be used as library entry points.

Output errors include failed writes and non-finite converted traces. A failed
write may leave a partial file. Applications redirecting `std::cout` must restore
the stream and clear its error state before reusing it.

`Input` records the main netlist and its includes to prevent output from
replacing them. If you fill `expNetlist` directly, also fill `inputFiles` for
any source files that need this protection.

## Results and timestep changes

`Simulation::results` contains the time axis and retained histories. Explicit
trace selection retains the values needed for those traces; default output
retains all matrix unknowns. `Results::sourceCurrents` stores requested source
samples as they were applied during simulation. `phaseBefore` stores the two
preceding phase values used when converting the first output samples.

`Results::xVector` and `Results::sourceCurrents` contain `History` values. A
`History` is a pointer-sized optional owning a `std::vector<double>`; it
provides `has_value()`, boolean conversion, `value()`, `*`, `->`, `emplace()`,
`reset()`, and equality. This replaces the inline `std::optional` storage used
by earlier builds and requires matching headers.

A timestep restart reconstructs the circuit and clears the previous results.
For direct component users, `Inductor::update_timestep` changes its component
stamps only; it does not rebuild the global matrix or integration histories.
Use the normal reconstruction path to change a simulation's timestep.

`Output` can consume result histories while it builds traces. The CLI uses
`Output(iObj, mObj, sObj, true)` (equivalently `write_output(..., true)`), so
each requested matrix and source-current history is released after its last
trace is built. `Output::traces` still contains the completed output. The
three-argument constructor and `write_output` keep the default library behavior
and retain `Simulation::results` for post-processing.

Model-IV helpers generate a single-junction test circuit. Each point starts
with fresh device histories. See [IV curves](sweeps.md#circuit-iv-versus-model-iv)
for the timing controls and the difference from a continuous circuit sweep.

## Random numbers and concurrent runs

Call `Rng::start_run(seed)` before creating each run's matrix. `Rng::rewind()`
resets the noise and spread streams, including a cached Gaussian sample;
JoSIM uses it when restarting at a smaller timestep.

Random engines are shared within the process. Run JoSIM on one designated
thread and finish one simulation before starting another. Use separate processes
for parallel sweeps. Do not draw from, reseed or share the generator while a
simulation is running.

Reproducible runs require the same build, circuit, seed, timestep and sampling
settings. Results are not guaranteed to be bit-identical across compilers or
platforms.

## Runtime optimizations in this checkout

`Simulation(input, matrix)` enables driven-inductor elimination, compact numeric
kernels, a direct block layout, KLU tuning, nodal condensation, a symmetric solver
and vector junction kernels. The input circuit and public trace/matrix numbering
are preserved. `SimulationOptions` is the optional third argument:

```cpp
SimulationOptions options;
options.parallelBlocks = false; // One simulation worker in this example.
options.tuneKlu = true;
options.condenseNodes = true;
options.symmetricSolve = true;
options.vectorJunctions = true;
options.reduceCoupledInductors = false; // auto mode enables it by default
options.autoCoupledReduction = true;    // automatic selection
options.referenceMode = false;          // force the full scalar reference path
Simulation simulation(input, matrix, options);
```

The leading fields are `reduceDrivenInductors`, `compactDevices`, `directLayout`,
`parallelBlocks`, `maxWorkers`, followed by the solver and kernel booleans.
`tuneKlu`, `condenseNodes`, `symmetricSolve`, and `vectorJunctions` default to
true, and `minNodalUnknowns` defaults to 16; smaller blocks retain KLU.
`reduceCoupledInductors` defaults to false. Its Schur elimination of small
mutually coupled inductor groups changes the floating-point solve order; on long
nonlinear transients such as the 32-bit AQFP KSA the difference can grow past
1 µA. With `autoCoupledReduction` enabled, the faster path is selected
automatically for all positive stop times because `coupledReductionHorizon`
defaults to infinity. Set a finite horizon (for example, `0.75e-9`) to keep
longer runs on the reference path. `-c`/`--coupled-reduction` forces the fast
path for any run. `referenceMode` (CLI `-r`/`--reference`) forces the full scalar
path and disables driven-inductor reduction; with the default rounded line
delays this reference follows stock arithmetic.
Library worker defaults remain automatic (`parallelBlocks=true`, `maxWorkers=0`),
respecting Linux CPU affinity. The CLI defaults to **one worker**; `-j N` or
`--threads N` together with `--blocks` requests up to N independent-block workers.
Worker count never exceeds the block count.

The trailing CLI ownership fields are `releaseComponentsAfterPrepare` and
`reloadRetryData`. The CLI releases cold device/setup storage after block
preparation and drops retry-only netlist data during the transient; if a
timestep retry occurs it reparses the original input through the callback.
Library callers should leave these defaults (false and empty) to retain full
device state and retry data. For the preceding runtime use:

```cpp
SimulationOptions previous{true,true,true,false,1,false,false,false,false};
```

### Domain solver

The CLI uses the [domain solver](performance.md#domain-solver) unless `-b`/`--blocks`
or `-r`/`--reference` is given. Library callers have to ask for it:

```cpp
SimulationOptions options;
options.domains = true;              // off by default
options.restTolerance = 1e-12;       // rad; 0 keeps every domain in every step
options.outputSamplesOnly = true;    // off by default
options.retainLineHistories = false; // required for circuits with lines
Simulation simulation(input, matrix, options);
```

It needs explicit traces. After the run only `results` is meaningful: devices keep
their initial state. With `outputSamplesOnly`, `results.storedSteps` lists the steps
that the histories and `results.timeAxis` contain, in ascending order; it is empty
if they contain every step. `results.simulatedSteps` is the number of steps of the
run. Circuits that the solver does not cover use the solvers above, and
`statistics().domainsDeclined` gives the reason. The other statistics are `domains`,
`domainGroups`, `separators`, `awakeShare` and `gapSteps`, the number of steps in
which some junction was beyond its subgap region.

### Transmission-line delay accuracy

Transmission-line delays are rounded to the nearest internal timestep by
default. Set `Input::accurateDelays = true` after parsing and before
`Matrix::create_matrix` to keep fractional delays: delays of one step or more
interpolate accepted port history, and sub-step delays use implicit
current-sample coupling. The equivalent CLI option is `-A`/`--accuracy` (alias
`--accurate-delays`). The default is false to preserve the existing fast,
stock-compatible behavior. This choice is baked into the line stamp when the
matrix is constructed, so changing it afterward does not take effect.

Unsupported device models, stochastic source generators and voltage-mode dynamics retain
the general implementation. The direct specialization supports ordinary
single-harmonic JJs, linear inductors, resistors, capacitors without explicit
`IC=`, lossless transmission lines, and deterministic independent
current/voltage/phase sources. The two ports of a transmission line share one
block so their delayed samples stay on the same worker. Capacitors with `IC=` use
the general initial-state path. Requested eliminated primary traces
retain the general reconstruction path. Loaded/nonlinear/cyclic clock networks
retain their previous reduction eligibility checks.

Internal JJ/resistor thermal noise is also supported for one connected block.
It retains the general kernel's Gaussian draw order, source cursors, and
per-step JJ conductance/amplitude update. Separate noisy blocks retain the
general path to preserve the process-global random stream without races.
Critical-current noise, gate controls and arbitrary CPR/temperature-dependent
models keep their existing eligibility rules. The thermal model is unchanged.

Within eligible blocks, nodal reduction eliminates resistor/JJ auxiliary
variables, linear-capacitor and linear-inductor currents, transmission-line
port currents, and grounded ideal-source and zero-ohm resistor constraints.
Small groups of mutually coupled inductors use the same bounded Schur
elimination. The reduction preserves original equation RHS/history terms and
reconstructs all requested unknowns. Ungrounded constraints, unsuitable pivots,
and excessive fill retain the block KLU system.
Small blocks keep their previous KLU decomposition and scalar junction loop.

The symmetric path requires an exactly symmetric matrix and finite positive
scaled LDL pivots with an acceptable pivot ratio. First and periodic solves are
checked against both condensed and original equations. Rejected pivots or bad
original-system residuals select the full block KLU system. Other nonsymmetric
KLU paths retain numeric-refactor growth/conditioning checks and fresh-factor
recovery. The LDL implementation runs on one thread and adds no BLAS dependency.
On eligible x86 systems, the solver packs rows of equal width at the same
dependency level into AVX2 lanes. It keeps each row's accumulation order and
projects directly into solver order between residual checks.

The junction path precomputes timestep coefficients, avoids copying diagnostic
history slots until the last five steps (recovering public final state exactly),
and batches sine calls. On supported GNU/Clang Linux x86-64 systems it uses the
system libmvec AVX2 ABI with runtime CPU checks. Unsupported CPUs/platforms,
tails, non-finite or large angles use scalar `std::sin`. No global fast-math
flags are used. Vector sine can differ in final bits from scalar sine; this is
not a bitwise-reproducibility mode. Set `vectorJunctions=false` for scalar kernels.

Public device histories and final numeric stamps remain coherent. Selective
reconstruction follows all trace and device-history dependencies. An overflow
bound forces complete reconstruction for extreme values; complete reconstruction
also runs for residual checks and at the final step. All workers join before
errors propagate or device objects are synchronized. A timestep retry rebuilds
all blocks on the same finer grid. Source storage stays bounded by circuit size,
plus requested histories.

Statistics include `originalUnknowns`, the **actual** `solverUnknowns`, eliminated
clock branches, compact device counts, `directLayout`, `independentBlocks`,
`workers`, `condensedBlocks`, `symmetricBlocks`, `symmetricFallbacks`,
`nodalFallbacks` and `vectorizedJunctions`. Counts describe the final timestep
attempt. A fully prescribed block may require no sparse solve at all.

This checkout uses ABI 13. Rebuild C++ consumers against matching headers and
libraries. The existing restriction on concurrently running independent public
`Simulation` objects still applies because random engines are process-global;
internal deterministic block workers use independent state and no random draws.
