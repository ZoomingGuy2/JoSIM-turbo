<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/img/banner-dark.svg">
    <img src="docs/img/banner-light.svg" alt="Josaic: fast simulation of superconducting circuits" width="100%">
  </picture>
</p>

**A fast simulator for superconducting circuits. It is a fork of JoSIM with a new engine: typically 20 to 65
times faster, with the same netlists, the same commands and the same waveforms.**

Josaic simulates superconducting circuits over time: RSFQ, AQFP, PCL, SQUIDs and
anything else made of Josephson junctions, inductors, resistors and transmission lines.
You describe the circuit in a SPICE-style netlist and get voltages, currents and phases as
a CSV file. It is based on [JoSIM](https://github.com/JoeyDelp/JoSIM) by Johannes Delport,
and it runs your JoSIM netlists as they are:

```sh
josim-cli -o result.csv my_circuit.cir
```

The name combines *Josephson* and *mosaic*: Josaic cuts a circuit into many small pieces, solves each one
in advance and [puts them back together](#how-does-it-work). Up to version 0.1.0 it was called JoSIM Turbo.

**[How much faster?](#how-much-faster)** ·
**[Can I trust the results?](#can-i-trust-the-results)** ·
**[Get it](#get-it)** ·
**[Use it](#use-it)** ·
**[Limits](#limits)**

## Why use it?

- **You run the same circuit many times.** Margins, yield and optimization take hundreds or
  thousands of runs. 1,000 runs of the 4-bit adder below take JoSIM 42 minutes and Josaic
  less than 2, on one core.
- **Your circuit is big.** The 32-bit AQFP adder below has 8,908 junctions and 7,517 line
  segments. For its full 3.6 ns JoSIM needs 26 GiB of memory. Josaic needs 0.25 GiB and
  16 seconds, so it runs on a laptop.
- **You need accurate timing.** At a timestep of 0.25 ps, as in the RSFQ circuits below, pulses are
  up to 1.4 ps off. With Josaic you can make the step so small that this error almost vanishes, and
  still finish before JoSIM does. See [below](#is-your-timestep-small-enough).
- **You simulate noise and jitter.** Thermal noise runs on the fast engine too, and the
  same seed gives the same noise as in JoSIM.

## How much faster?

Whole runs on one core, from reading the netlist to writing the CSV file, with the same
timestep and the same output:

| Circuit | Logic | Junctions | JoSIM 3.1.0 | Josaic | Faster | Memory |
|---|---|---:|---:|---:|---:|---:|
| [JTL string](test/ex_jtl_string.cir) | RSFQ | 2,006 | 4.57 s | 0.067 s | **68×** | 48 → 37 MiB |
| [Partial-product generator of an 8-bit multiplier](test/ex_gen_pp_ipht.cir) | RSFQ | 3,904 | 5.62 s | 0.17 s | **32×** | 88 → 62 MiB |
| [4-bit Kogge–Stone adder](test/ex_ksa4bit.cir) | RSFQ | 2,095 | 2.53 s | 0.11 s | **23×** | 65 → 50 MiB |
| the same with thermal noise at 4.2 K | RSFQ | 2,095 | 3.15 s | 0.25 s | **13×** | 67 → 54 MiB |
| Multiply–accumulate unit on a multi-chip module | RSFQ | 5,672 | 57.7 s | 1.63 s | **33×** ¹ | 141 → 91 MiB |
| Multiplexer | PCL | 1,060 | 6.79 s | 0.21 s | **33×** | 37 → 31 MiB |
| 8-bit Kogge–Stone adder | PCL | 1,105 | 189 s | 5.81 s | **32×** | 141 → 92 MiB |
| 32-bit Kogge–Stone adder, first 1.5 ns | AQFP | 8,908 | 231 s | 6.79 s | **34×** ² | 10.9 GiB → 176 MiB |

¹ The processor lowered its clock from 2.7 to 2.5 GHz in two of the three JoSIM runs. The factor is for equal clocks.

² Measured with a local build of the same code. The package needs 6% more time for this circuit.

These are measured times on Linux with an Intel Core i9-12900K at 2.7 GHz. Both programs ran on the
same core, in turns. Josaic was measured as version 0.1.0; version 1.0.0 is the same simulator under its new name. If you build JoSIM yourself with a newer compiler, for this processor only, it
needs between 9% less and 6% more time. The three circuits with a link are in this repository, so you can
[repeat the measurement](benchmarks/memory/README.md). [Runtime and memory](docs/performance.md) has the
details.

**Windows, Mac and ARM.** All packages contain the same engine. On the test computers of GitHub it ran
the three circuits with a link 17 to 103 times faster than the official JoSIM for the same system:

| Computer | JTL string | 4-bit adder | Partial products |
|---|---:|---:|---:|
| Linux, AMD EPYC 7763 | 46× | 18× | 23× |
| Linux, ARM Neoverse-N2 | 53× | 18× | 23× |
| macOS, Apple M1 | 103× | 25× | 48× |
| macOS, Intel Core i7-8700B | 54× | 20× | 41× |
| Windows, AMD EPYC 7763 | 41× | 17× | 21× |

## Can I trust the results?

**At the same timestep you get the waveforms of JoSIM.** Josaic solves the same equations with the
same integration method, the same junction model and the same noise. In the RSFQ and PCL
circuits above, no printed voltage differs from JoSIM by more than 10⁻¹⁰ V.

**An independent simulator agrees.** We also ran the circuits in
[WRspice](http://wrcad.com), which shares no code with JoSIM. The smaller the timesteps of
both programs, the closer their results came.

### Is your timestep small enough?

A timestep that is too coarse shifts pulses in time. The error falls with the square of the step: a
step 10 times smaller is 100 times more accurate, and takes 10 times as long. That is a good
use for a faster engine.

The table shows how far the worst pulse of each circuit is off at the timestep in its
netlist, and how far at the smaller step that Josaic can run **in the time JoSIM needs for
the coarse one, or less**:

| Circuit | Netlist's step | Off by, JoSIM 3.1.0 | Off by, Josaic in the same time or less | More accurate | WRspice check |
|---|---:|---:|---:|---:|---:|
| 4-bit Kogge–Stone adder, RSFQ | 0.25 ps | 159 fs | 0.009 fs at 0.005 ps | **10,000×** | 3.92 fs |
| Partial-product generator, RSFQ | 0.25 ps | 49.3 fs | 0.041 fs at 0.0039 ps | **1,000×** | 5.13 fs |
| JTL string, RSFQ | 0.25 ps | 88.6 fs | 0.040 fs at 0.0039 ps | **2,000×** | 2.07 fs |
| Multiply–accumulate unit, RSFQ | 0.25 ps | 1,362 fs | 1.24 fs at 0.01 ps | **1,000×** | 42.8 fs |
| Multiplexer, PCL | 0.1 ps | 34.1 fs | 0.038 fs at 0.0031 ps | **800×** | 1.59 fs |
| 8-bit Kogge–Stone adder, PCL | 0.02 ps | 1.02 fs | 0.016 fs at 0.0025 ps | **60×** | 0.009 fs |

"Off by" is the largest shift of any pulse against the converged result, a Josaic run
at a still smaller step. The 4-bit adder gains the most because its transmission lines fit the smaller
step, but not the coarse one. "WRspice check" is how close WRspice comes to the converged result at the
smallest step we gave it. What is left there is mostly the timestep error of WRspice.

![Clock output of the multiply–accumulate unit: JoSIM at 0.25 ps is 1.4 ps late; Josaic at 0.01 ps and WRspice agree](docs/img/turbo_timestep.png)

*The clock pulse at the output of the multiply–accumulate unit, 1.05 ns after it entered. Josaic needed
less time for the blue curve than JoSIM for the orange one.*

At the same step, JoSIM and Josaic are off by the same amount. A good start for RSFQ circuits is a step of
0.05 ps: it kept all pulses in these circuits within 41 fs, and Josaic still ran
7 to 45 times faster than JoSIM at 0.25 ps. To check your own circuit, save the script
[`timestep.py`](benchmarks/accuracy/timestep.py). It runs a netlist at several steps and shows how far
each result is off:

```sh
python3 timestep.py josim-cli my_circuit.cir
```

### Many short transmission lines?

JoSIM rounds the delay of every line to a whole number of timesteps, at least one, and Josaic does the
same by default. In the 32-bit AQFP adder the clock runs through 3,485 segments in series, and 2,584 of
them have a delay of only 20 fs. At the timestep of the netlist each of these becomes 31 fs long. This
adds up: the clock reaches the outputs 28 ps late, and some of them carry wrong bits, in both programs.
JoSIM does not tell you. Josaic prints a warning if the delays in your netlist fit the timestep badly, and
it suggests a better one. Two things help:

- Choose a smaller timestep that divides your shortest delays. At 0.01 ps the outputs of the adder are
  typically within 0.03 ps of the right time, and Josaic needs 37 seconds for it.
- Or add `-A`. Josaic then uses the exact delays at any timestep, but on its previous, slower
  engine.

All measurements are on the page [Accuracy](docs/accuracy.md).

## Get it

Download the package for your computer from the
[latest release](https://github.com/ZoomingGuy2/Josaic/releases/latest), unpack it and run
`bin/josim-cli`. There is nothing to install.

| Computer | Package |
|---|---|
| Windows | `windows-x64` |
| Mac with Apple Silicon | `macos-arm64` |
| Mac with Intel processor | `macos-x86_64` |
| Linux, Intel or AMD | `linux-x64-rhel6` |
| Linux, ARM | `linux-arm64-rhel7` |

All packages are built from the same code and contain the same engine. An Intel or AMD processor needs AVX2 for
it, which Intel Core has since 2013 and every AMD Ryzen has. On an older one Josaic uses its previous
engine, which is slower and gives the same results.

- **Linux:** keep the directories `bin` and `lib` together.
- **macOS:** if the system refuses to open the program, run
  `xattr -dr com.apple.quarantine bin/josim-cli` once.
- **Windows:** if SmartScreen warns, choose **More info → Run anyway**.

### Build it yourself

You need Git, Python 3, CMake 3.21 or newer, and GCC or Clang:

```sh
git clone https://github.com/ZoomingGuy2/Josaic.git
cd Josaic
cmake -S . -B build/dev -DCMAKE_BUILD_TYPE=Release
cmake --build build/dev --parallel 4
build/dev/josim-cli -o adder.csv test/ex_ksa4bit.cir
```

The [build instructions](docs/DEVELOPMENT.md) cover Windows, the tests and the C++ library.

## Use it

```sh
josim-cli -o result.csv my_circuit.cir        # .csv, .dat or .raw
josim-cli -V 1 -o result.csv my_circuit.cir   # also show the timestep and the engine that were used
josim-cli -A -o result.csv my_circuit.cir     # exact delays of transmission lines
```

The program is still called `josim-cli`, so your scripts keep working. If you also use the original JoSIM,
`josim-cli -v` tells the two apart: Josaic 1.0.0 prints `v1.0.0`, and JoSIM 3.1.0 prints `v3.1.0`.

Everything else works as in JoSIM 3.1.0: see the [syntax guide](docs/syntax.md) and the
[examples](docs/ex_usage.md). For sweeps, start one process per value, as many at a time as you
have cores; [this helper](docs/sweeps.md) prepares and collects the runs.

## Limits

Josaic takes the same netlists as JoSIM 3.1.0, but not all of them can use the new engine. The following run
with older methods, which were still 1.3 to 2.2 times faster than JoSIM in our tests:

- netlists without `.print`, `.plot` or `.save`, because then every signal is recorded;
- voltage mode (`-a 0`); phase mode is the default;
- junctions with a gate, with a temperature-dependent critical current or with several harmonics in the
  current–phase relation, and critical-current noise;
- controlled sources, `noise` sources, nonlinear inductors and capacitors with `IC=`;
- runs in which more than 200 junctions are above their gap voltage at the same time.

`-A` runs on the previous engine if a line delay is not a multiple of the timestep. That is slower than the new one,
but 4.5 times faster than JoSIM on the 4-bit adder. With `-V 1`, a line that starts with `Domains`
shows that the new engine ran.

Also keep in mind:

- One simulation uses one core.
- AQFP gates with almost no input current decide by a hair. Any small change, such as another
  timestep or another simulator, can flip such a bit. In the 32-bit adder this
  affects about one output bit in ten; [here](docs/accuracy.md#circuits-that-decide-by-a-hair) is how to find them.
- The project is young. If a result looks wrong, compare it with `josim-cli -r`, which follows
  JoSIM's own method, and [tell us](https://github.com/ZoomingGuy2/Josaic/issues).

## How does it work?

JoSIM solves one large system of equations again at every timestep. Josaic cuts the circuit into
small pieces, about the size of a gate, and solves the linear equations of each piece once, before the
run starts. A timestep then takes a few multiplications of small matrices, four numbers at a
time. Identical cells share their matrices, and parts of the circuit where nothing happens are skipped
until a pulse arrives. [Runtime and memory](docs/performance.md#domain-solver) explains the details.

## More

- [Manual](docs/index.md) · [Accuracy](docs/accuracy.md) · [Runtime and memory](docs/performance.md) ·
  [Changelog](CHANGELOG.md)
- For developers: [build and test](docs/DEVELOPMENT.md) · [C++ library](docs/API.md) ·
  [releases](docs/RELEASE_POLICY.md)

## Credits

Johannes Delport wrote JoSIM, under IARPA contract SuperTools (via the U.S. Army Research Office
grant W911NF-17-1-0120). Josaic is a fork of it that is maintained separately and builds on upstream commit
[`febd56f`](https://github.com/JoeyDelp/JoSIM/commit/febd56f6fc97773c14d6ff02267cb6d9c851bbb4). Please report
problems with Josaic [here](https://github.com/ZoomingGuy2/Josaic/issues), not to the
original project.

If you publish results, please cite the JoSIM paper,
[JoSIM — Superconductor SPICE Simulator](https://ieeexplore.ieee.org/document/8633946/), and name the
version of Josaic that you used. You can support the author of JoSIM here:

[!["Buy Me A Coffee"](https://www.buymeacoffee.com/assets/img/custom_images/orange_img.png)](https://www.buymeacoffee.com/joeydelp)
[![Sponsor](https://img.shields.io/static/v1?label=Sponsor&message=%E2%9D%A4&logo=GitHub&color=%23fe8e86)](https://github.com/sponsors/JoeyDelp)

Josaic is free software under the [MIT license](LICENSE). Some components have
[their own licenses](THIRD_PARTY_NOTICES.md).
