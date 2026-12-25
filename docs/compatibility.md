# Updating

## From 0.1.0 to 1.0.0

The program is now called `josaic` instead of `josim-cli`. Change the name in your scripts, or give
them [a link with the old one](index.md#timeex-and-other-tools). Netlists, options, output files and results
stay the same.

The C++ library `josim` and the helper `josim-worker` keep their names, and the ABI is the same. C++
applications that ask for version 0.1.0 in `find_package` have to ask for 1.0.0.

## From JoSIM 3.1 to Josaic

Netlists, options and output files stay the same. At the same timestep the results
do, too; the [accuracy page](accuracy.md) lists how closely they agree. What can differ:

- Rounding errors, in the last digits. A circuit that
  [decides by a hair](accuracy.md#circuits-that-decide-by-a-hair) can therefore
  decide differently in a few cases.
- The command line has additional options: `-A` uses exact delays of transmission
  lines, `-b` selects the previous engine, and `-r` follows JoSIM's own method.
  With `-b`, `-j` sets the number of threads for circuits with independent parts.
- C++ applications have to be rebuilt; see [below](#c-applications).

## From JoSIM 3.0 to 3.1

JoSIM 3.1 adds [capacitor initial voltages](model_limits.md#capacitor-voltage),
[BETA_C for RTYPE=0 junctions](model_limits.md#beta-c) and
[quadratic nonlinear inductors](model_limits.md#nonlinear-inductance).
Capacitor `IC=` requires `.TRAN ... DST`. The 3.1.0 binaries reject phase and
controlled sources in IC runs; source builds after 3.1.0 support these sources
with consistent initial constraints. `ALPHA=` specifies differential inductance,
so its cubic self-flux term includes a factor of one third.

Voltage-mode mutual inductors now use the same preceding current samples for
all coupled branches. This correction can change results in existing coupled
circuits. Recheck timestep convergence when comparing them with 3.0.

## From releases before 3.0

Several fixes change simulation results, particularly phase accumulation,
startup, subcircuit parameters, model IV curves and noise. Recheck timestep,
settling time and output sampling when comparing older results with 3.0.
A matching seed does not reproduce the same noise waveform across versions.
The [noise guide](noise_sources.md) explains the corrected bandwidth and
junction thermal-noise calculations.

Named subcircuit parameters and hierarchical pin outputs now work as described
in the [syntax guide](syntax.md#subcircuits). Invalid trace requests, malformed
waveforms and invalid model values produce errors. Output files cannot overwrite
the main netlist or one of its includes.

KLU is the supported solver. The old SuperLU and OpenMP options (`SLU=ON`,
`USING_OPENMP=ON`, `-x` and `-p`) have been removed because they did not provide
working alternative simulation modes. Run independent simulations in separate
processes. Eligible deterministic phase-mode
circuits support workers for independent blocks within one simulation. The CLI
defaults to one worker; use `--blocks --threads N` for additional workers.
See [runtime options](API.md#runtime-optimizations-in-this-checkout).

The old `ivcurve.py` and `noise_insert.py` scripts are retired. Use the
[circuit-sweep helper](sweeps.md) and native `.TEMP`/`.NEB` controls instead.

## C++ applications

Rebuild applications, including those built for JoSIM 3.0 and 3.1, using the headers
and libraries from the same installation. Capacitor initialization and nonlinear
inductors change public type layouts. JoSIM exposes C++ types,
so the compiler and C++ runtime must also be compatible.

The CMake target is `josim::josim`:

```cmake
find_package(josim 1.0.0 CONFIG REQUIRED)
target_link_libraries(my_simulator PRIVATE josim::josim)
```

This optimized build uses shared-library ABI version 13 (upstream 3.1 uses 4).
Applications using earlier headers or ABI versions must be rebuilt; the runtime
workspaces, waveform cursor, compact device arrays, matrix reduction, block
runtime options, transmission-line delay-accuracy state and nodal solver
controls change class layouts. See [Embedding JoSIM](API.md) for
error handling, result storage and the restrictions on concurrent runs.
