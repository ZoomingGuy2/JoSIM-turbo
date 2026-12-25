# Building JoSIM

JoSIM requires a C++17 compiler, a C11 compiler, CMake 3.21 or newer and Python 3.
KLU is the sparse solver used by both the executable and the C++ library.

## Build and test

From the repository root:

```bash
cmake -S . -B build/dev -DCMAKE_BUILD_TYPE=Release
cmake --build build/dev --config Release --parallel 4
ctest --test-dir build/dev -C Release --output-on-failure --timeout 90
```

The executable is `build/dev/josim-cli`. With a multi-configuration generator on
Windows, use `build/dev/Release/josim-cli.exe`.

On Windows, add `-T ClangCL` to the first command to build with Clang, like the
release package. Clang is part of Visual Studio ("C++ Clang tools for Windows").
Microsoft's own compiler works too, but leaves out the AVX2 code of the previous engine. A
build with GCC (MinGW) does not contain the [domain solver](performance.md#domain-solver).

The default build links jemalloc when available. The CLI and worker keep
jemalloc's allocation throughput but set a 50 ms dirty-page decay and zero
muzzy decay so freed pages are returned promptly. Configure with
`-DJOSIM_USE_JEMALLOC=OFF` to use the system allocator; numerical results are
unchanged.

Release builds use the pinned jemalloc 5.4.0 source in
`cmake/dependency_sources.cmake`. Linux packages bundle
`lib/libjemalloc.so.2` and resolve it relative to the executable; macOS and
Windows packages link jemalloc statically.

### Profile-guided build

For a speed-first build, GCC's native tuning and profile-guided optimization
can be layered on top: an instrumented
`-march=native -fprofile-generate -ffp-contract=off` build can be trained on the
timed benchmark workloads plus an AQFP reference run, then rebuilt with
`-march=native -fprofile-use -fprofile-correction -ffp-contract=off`. Remove
stale `.gcda` files before retraining. The contraction setting keeps the scalar
reference path's floating-point operations stock-matching; without it, FMA
contraction can change long reference trajectories beyond the trace tolerance.
The algorithmic optimizations and correctness tests do not depend on profile
data; a normal Release build uses the same code paths. The published
runtime/memory benchmark uses the default non-PGO build.

CMake downloads the solver sources and checks their SHA-256 hashes. For an
offline build, download them beforehand:

```bash
cmake -DJOSIM_DEPENDENCY_DIR=build/dependencies -P cmake/prepare_dependencies.cmake
cmake -S . -B build/dev -C build/dependencies/sources.cmake
```

`sources.cmake` contains absolute paths. Regenerate it if the dependency
directory is moved to another machine or location.

The old SuperLU and OpenMP options are no longer supported. `SLU=ON` and
`USING_OPENMP=ON` produce configuration errors. Independent simulations can
be run in separate processes.

## Install the library

```bash
cmake --install build/dev --config Release --prefix build/install
```

Set `CMAKE_PREFIX_PATH` to the installation directory in your application, then
use `find_package(josim 0.1.0 CONFIG REQUIRED)` and link `josim::josim`. See
[Embedding JoSIM](API.md) for the calling sequence and error handling.

| Option | Library and runtime |
|---|---|
| Default | Static JoSIM and KLU; default compiler runtime |
| `BUILD_SHARED_LIBS=ON` | Shared JoSIM with static KLU |
| `MAKING_STATIC_BUILD=ON` | Static JoSIM and KLU; static MSVC runtime on Windows, static C++ runtime with GNU/Linux |

The last two options cannot be combined. macOS uses its system runtime. A static
C++ runtime on Linux does not make glibc static. Older GNU compilers may need
`stdc++fs`; CMake checks this when configuring.

The installed executable finds shared JoSIM relative to its installation.
Windows applications using the shared library must make the installation's
`bin` directory available to the DLL loader.

For repeated local trials, build `josim-worker` alongside `josim-cli` with
`cmake --build build/dev --config Release --target josim-worker`. The worker
uses a binary stdin/stdout protocol for compatible clients such as qCS. Use a
worker and CLI built from the same revision. For direct netlist simulation,
use `josim-cli`.

## Tests and coverage

CTest runs the circuit examples, numerical comparisons, input/output tests and
an application built against the installed library. Use `ctest --test-dir build/dev -N` to list the tests.

For AddressSanitizer, UndefinedBehaviorSanitizer and leak detection:

```bash
cmake -S . -B build/sanitizers -DCMAKE_BUILD_TYPE=Debug \
  -DCMAKE_C_COMPILER=clang -DCMAKE_CXX_COMPILER=clang++ \
  -DJOSIM_SANITIZERS=ON
cmake --build build/sanitizers --parallel 4
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 \
UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1 \
  ctest --test-dir build/sanitizers --output-on-failure --timeout 120
```

These settings also instrument the solver dependencies. Leak detection needs
an environment that permits process inspection.

For coverage, use matching versions of Clang, `llvm-cov` and `llvm-profdata`:

```bash
python3 -B tools/coverage.py --build-dir build/coverage --output artifacts/coverage
python3 -B tools/check_coverage.py --summary artifacts/coverage/summary.json \
  --output artifacts/coverage/policy.json
```

Use a new build/output directory for each run. The report covers JoSIM source
and headers; solver dependencies, the spline library, generated code and tests
are excluded. The second command checks the result against the project's
coverage requirements.

[Reference circuit data](https://github.com/JoeyDelp/JoSIM/tree/master/test/reference)
and the scripts used to regenerate it are described in the test directory.
The [Python utilities](python_utilities.md) have a separate set of dependencies.

To regenerate numerical reference data or run the longer noise comparisons,
install the optional scientific dependencies:

```bash
python3 -m venv build/science
build/science/bin/python -m pip install -r tools/requirements-qualification.txt
```

Use Python 3.11 or newer. The buffer and SQUID examples describe the comparison
commands; these dependencies are not needed to build or run JoSIM.

### Checks of the domain solver

The test `regression::domains` compares the
[domain solver](performance.md#domain-solver) with the reference path on circuits
that reach each of its parts. Two longer checks are meant for changes to this
solver. They are not part of the default build or of CTest.

`josim-domain-fuzz` compares the two on random circuits, on Linux and macOS:

```bash
cmake --build build/dev --target josim-domain-fuzz
build/dev/test/josim-domain-fuzz --count 20000 --jobs 8
```

Repeat it with `--low-gaps`, `--large`, `--everything` and `--recording`;
`--help` explains these options. A circuit that fails is written to the current
directory, and `--shrink FILE` reduces it to a few lines. Circuits in which tiny
changes of the component values matter as much are counted but not judged. About
one circuit in 40,000 fails although nothing is wrong, by a small margin and with
a timestep of a few femtoseconds, see [rounding](numerics.md#domain-solver).

`test/domain_faults.py` checks the test itself. It builds the solver with one
deliberate fault after another, and `regression::domains` has to notice each:

```bash
cmake --build build/dev --target josim-domain-regression
python3 -B test/domain_faults.py build/dev
```

It needs Linux and the Makefile generator, and takes about a minute on a desktop
computer.

## Build the manual

Use Python 3.11 or newer:

```bash
python3 -m venv build/documentation-env
build/documentation-env/bin/python -m pip install -r tools/requirements-docs.txt
build/documentation-env/bin/mkdocs build --strict --site-dir build/documentation
build/documentation-env/bin/python -B tools/check_docs.py \
  --site-dir build/documentation --output artifacts/documentation/links.json
```

On Windows, the environment's executables are under `Scripts/` instead of `bin/`.
