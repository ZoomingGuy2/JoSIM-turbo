# Accuracy

This page answers three questions with measurements. Does Josaic give the results of
JoSIM? Are these results right? Which timestep does a circuit need?

In short:

- At the same timestep, Josaic and JoSIM 3.1.0 print the same voltages, to within 10⁻¹⁰ V.
- WRspice, an independent simulator, comes closer and closer to Josaic as the timesteps of both
  get smaller.
- At a timestep of 0.25 ps, the worst pulse of each of our RSFQ circuits is 0.05 to 1.4 ps off. The
  error falls with the square of the step.
- Transmission lines whose delay is not a multiple of the timestep need `-A` or a smaller step.

All of this is about the numerical error only. How well a junction model describes your
process is another matter.

## Josaic and JoSIM at the same timestep

Josaic integrates the same equations with the same method as JoSIM 3.1.0. The largest
difference between their output files:

| Circuit | Timestep | Largest difference |
|---|---:|---:|
| JTL string | 0.25 ps | 1 × 10⁻¹⁶ V |
| Partial-product generator of an 8-bit multiplier | 0.25 ps | 1 × 10⁻¹³ V |
| 4-bit Kogge–Stone adder | 0.25 ps | 1 × 10⁻¹⁴ V |
| the same with thermal noise at 4.2 K | 0.25 ps | identical |
| Multiply–accumulate unit on a multi-chip module | 0.25 ps | 1 × 10⁻¹¹ V |
| Multiplexer | 0.1 ps | identical |
| 8-bit Kogge–Stone adder | 0.02 ps | 1 × 10⁻¹⁰ V |
| 32-bit Kogge–Stone adder, first 1.5 ns | 0.03125 ps | 2 × 10⁻¹¹ A |

The CSV files have 15 digits. "Identical" means that the two files are the same, byte for
byte.

In the 32-bit AQFP adder 473 of the 475 output pulses agree, and the typical shift between
them is zero. The other two belong to output Sum 11, which
[decides by a hair](#circuits-that-decide-by-a-hair).

## The error of the timestep

JoSIM and Josaic integrate with a second-order method (BDF2) and a fixed timestep. Once the step is
small enough, halving it divides the error by four. The tables compare runs at several steps with a
reference at a still smaller one.

Largest shift of any pulse, in fs:

| Circuit | Netlist's step | 1 × | 1/2 | 1/4 | 1/8 | 1/16 | 1/32 | 1/64 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| JTL string | 0.25 ps | 88.6 | 26.4 | 7.20 | 2.27 | 0.607 | 0.149 | 0.030 |
| Partial-product generator | 0.25 ps | 49.3 | 14.8 | 3.94 | 1.02 | 0.269 | 0.078 | 0.031 |
| Multiply–accumulate unit | 0.25 ps | 1,362 | 175 | 48.1 | 12.0 | 2.85 | 0.573 | reference |
| Multiplexer | 0.1 ps | 34.1 | 8.96 | 2.32 | 0.585 | 0.140 | 0.029 | reference |
| 8-bit Kogge–Stone adder | 0.02 ps | 1.02 | 0.255 | 0.061 | 0.012 | reference | – | – |

Largest error of any printed voltage at any time, in µV:

| Circuit | Netlist's step | 1 × | 1/2 | 1/4 | 1/8 | 1/16 | 1/32 | 1/64 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| JTL string | 0.25 ps | 196 | 46.0 | 13.2 | 3.36 | 0.829 | 0.197 | 0.039 |
| Partial-product generator | 0.25 ps | 8.01 | 2.14 | 0.540 | 0.135 | 0.033 | 0.0079 | 0.0035 |
| Multiply–accumulate unit | 0.25 ps | 1,493 | 202 | 85.4 | 42.2 | 10.9 | 2.62 | reference |
| Multiplexer | 0.1 ps | 53.9 | 16.1 | 4.35 | 1.11 | 0.270 | 0.054 | reference |
| 8-bit Kogge–Stone adder | 0.02 ps | 0.520 | 0.130 | 0.031 | 0.0062 | reference | – | – |

Stock JoSIM was run at the netlist's own step, the first column. Its errors are those of
Josaic in every digit shown. The 4-bit adder has transmission lines and follows
[below](#transmission-lines).

A late pulse also causes the largest voltage errors, because its edges are steep. In the
multiply–accumulate unit the clock pulse leaves 1.4 ps late, 1.05 ns after it entered:

![The clock output of the RSFQ multiply–accumulate unit at several timesteps](img/turbo_timestep.png)

**LC ladders need a small step.** This unit is worse at 0.25 ps than the square law predicts. It models its
passive lines by LC ladders with a delay of about 0.3 ps per section, √(LC), and a step of 0.25 ps
does not resolve them. We tested one such line of 3 mm between its driver and its receiver: with
0.25 ps the pulse at its end is 17 % too low, with 0.0625 ps 1.7 %.

### The same time, a smaller error

Because Josaic is faster, it can use a smaller step in the time that JoSIM needs for the
step in the netlist:

| Circuit | JoSIM 3.1.0: step, time | Largest shift | Josaic: step, time | Largest shift | More accurate |
|---|---:|---:|---:|---:|---:|
| 4-bit Kogge–Stone adder | 0.25 ps, 2.53 s | 159 fs | 0.005 ps, 2.06 s | 0.009 fs | 10,000× |
| Partial-product generator | 0.25 ps, 5.62 s | 49.3 fs | 0.0039 ps, 5.25 s | 0.041 fs | 1,000× |
| JTL string | 0.25 ps, 4.57 s | 88.6 fs | 0.0039 ps, 1.37 s | 0.040 fs | 2,000× |
| Multiply–accumulate unit | 0.25 ps, 57.7 s | 1,362 fs | 0.01 ps, 44.7 s | 1.24 fs | 1,000× |
| Multiplexer | 0.1 ps, 6.79 s | 34.1 fs | 0.0031 ps, 3.78 s | 0.038 fs | 800× |
| 8-bit Kogge–Stone adder | 0.02 ps, 189 s | 1.02 fs | 0.0025 ps, 46.8 s | 0.016 fs | 60× |

The reference has at most half the step of the Josaic run, and the shift of that run is corrected for
the remaining error of the reference. "More accurate" is the ratio of the two shifts, rounded
down to one digit.

## Comparison with WRspice

[WRspice](http://wrcad.com) 4.3.23 shares no code with JoSIM. It chooses its steps itself, up to a
limit, and iterates every step until it has converged (Gear integration of order 2, `reltol` 10⁻⁶,
`abstol` 10⁻¹² A, `vntol` 10⁻⁹ V). A script converted the netlists, with the same junction model
(`RTYPE=1`). The results of WRspice were interpolated to the print times of JoSIM.

If both programs are right, their results must come closer as their steps get smaller. They do,
in every circuit. The table gives the largest pulse shift and the largest voltage error between
WRspice at the given step limit and

- Josaic at its smallest step, and
- JoSIM 3.1.0 at the step of the netlist.

| Circuit and compared time | WRspice step, at most | Josaic: shift | Josaic: error | JoSIM: shift | JoSIM: error |
|---|---:|---:|---:|---:|---:|
| JTL string, 2,000 ps | 0.25 ps | 21.7 fs | 24.1 µV | 73.8 fs | 206 µV |
|  | 0.0625 ps | 7.67 fs | 12.0 µV | 84.3 fs | 201 µV |
|  | 0.0312 ps | 2.07 fs | 3.07 µV | 87.5 fs | 197 µV |
| Partial-product generator, 1,000 ps | 0.125 ps | 79.6 fs | 12.7 µV | 129 fs | 15.4 µV |
|  | 0.0625 ps | 20.3 fs | 3.26 µV | 69.6 fs | 7.50 µV |
|  | 0.0312 ps | 5.13 fs | 0.823 µV | 54.4 fs | 7.88 µV |
| 4-bit Kogge–Stone adder, 1,000 ps | 0.0625 ps | 56.0 fs | 83.1 µV | 119 fs | 237 µV |
|  | 0.0312 ps | 15.5 fs | 24.1 µV | 143 fs | 274 µV |
|  | 0.0156 ps | 3.92 fs | 6.15 µV | 155 fs | 290 µV |
| Multiply–accumulate unit, 1,200 ps | 0.125 ps | 1,282 fs | 1,493 µV | 188 fs | 195 µV |
|  | 0.0625 ps | 648 fs | 1,002 µV | 714 fs | 1,014 µV |
|  | 0.0312 ps | 170 fs | 306 µV | 1,192 fs | 1,423 µV |
|  | 0.0156 ps | 42.8 fs | 80.8 µV | 1,320 fs | 1,478 µV |
| Multiplexer, 2,345 ps | 0.1 ps | 74.2 fs | 93.3 µV | 48.4 fs | 41.9 µV |
|  | 0.025 ps | 6.30 fs | 8.18 µV | 27.8 fs | 45.8 µV |
|  | 0.0125 ps | 1.59 fs | 2.07 µV | 32.5 fs | 51.8 µV |
| 8-bit Kogge–Stone adder, 410 ps | 0.01 ps | 0.032 fs | 0.157 µV | 0.55 fs | 0.264 µV |
|  | 0.005 ps | 0.009 fs | 0.039 µV | 0.58 fs | 0.363 µV |

So WRspice confirms the small-step result of Josaic. Once its step is small, halving it again divides
what remains between the two by about four, so this is mostly the timestep error of WRspice.
With coarse steps both programs err in the same direction: in the multiply–accumulate unit WRspice at
0.125 ps is nearly as late as JoSIM at 0.25 ps.

## Transmission lines

JoSIM rounds the delay of every lossless line (`T`) to a whole number of timesteps, at least
one. Josaic does the same by default, so that the results agree. The error of a single line is
at most half a step, or up to a whole one for a line much shorter than the step. It adds up over
lines in a row, and it does not fall smoothly with the step: it vanishes when the step
divides the delay.

Josaic prints a warning if the rounding makes some lines more than 10% too long or too short and the errors
of these lines add up to more than 0.1 ps and more than one timestep. It suggests a round timestep that keeps
every line within 1%, or `-A`. JoSIM rounds without a message.

With `-A` Josaic uses the exact delays at any step. It interpolates the recorded wave, and
solves for the present sample where a line is shorter than one step. If a delay is not a
multiple of the step, such a run uses the [previous engine](performance.md#block-solver).

### RSFQ adder with 241 lines

In the 4-bit Kogge–Stone adder 192 of the 241 delays are not multiples of 0.25 ps, but all of
them are multiples of 0.01 ps. Largest pulse shift and largest voltage error:

| Timestep | Rounded delays (default, as JoSIM) | Exact delays (`-A`) |
|---:|---:|---:|
| 0.25 ps | 159 fs, 295 µV | 26.8 fs, 138 µV |
| 0.125 ps | 106 fs, 123 µV | 13.6 fs, 40.0 µV |
| 0.0625 ps | 30.8 fs, 57.4 µV | 2.04 fs, 11.1 µV |
| 0.05 ps | 40.8 fs, 54.4 µV | 1.26 fs, 6.74 µV |
| 0.03125 ps | – | 0.31 fs, 2.77 µV |
| 0.025 ps | 14.7 fs, 20.1 µV | 0.17 fs, 1.86 µV |
| 0.01 ps | 0.028 fs, 0.303 µV | the same |

### AQFP adder with 7,517 line segments

The clock of the 32-bit AQFP adder is a single line that runs through all 3,484 gates. The netlist
builds it from 3,485 short segments in series, 690 ps long in total. 2,584 of them have a
delay of 20 fs. The netlist asks for a step of 1 ps, which JoSIM lowers to 0.03125 ps, still
more than 20 fs. Each of these segments then takes 31.25 fs. Added up along the line, the rounding of all
segments delays the clock by 28.1 ps at the output gates. That explains the first row of the table:

| Timestep | Delays | Off by | Bits that differ | Time |
|---:|---|---:|---:|---:|
| 0.03125 ps | rounded (default), also JoSIM 3.1.0 | 27.9 ps late | 39 | 16.2 s (Josaic) |
| 0.02 ps | rounded | 0.25 ps early | 27 | 27.1 s |
| 0.01 ps | rounded | 0.03 ps early | 17 | 37.1 s |
| 0.005 ps | rounded | 0.03 ps late | 22 | 77.3 s |
| 0.0025 ps | rounded | 0.01 ps late | 13 | 169 s |
| 0.03125 ps | exact (`-A`) | less than 0.001 ps | 9 | about 10 min |
| 0.001 ps | whole steps | reference |  | about 6 min |

"Off by" is the median over all output pulses, measured against the run at 0.001 ps, where
every delay is a whole number of steps. "Bits that differ" counts the output bits, out of 396, that are not those
of that run. The [next section](#circuits-that-decide-by-a-hair) explains why this number does not go
to zero.

### AQFP output buffer against WRspice

The [four-junction buffer](https://github.com/ZoomingGuy2/Josaic/blob/master/benchmarks/accuracy/README.md)
is cut out of that adder at the point with its largest error (output Sum 11). Its four lines have
delays between 20 fs and 2.3 ps. The reference is a WRspice run with exact delays and steps of at
most 0.98 fs.

| Timestep | Delays | Zero crossing of the output current | RMS error (µA) |
|---:|---|---:|---:|
| 0.03125 ps | rounded, JoSIM 3.1.0 | 292 fs late | 1.54 |
| 0.03125 ps | rounded, Josaic | 281 fs early | 0.97 |
| 0.03125 ps | exact (`-A`) | 49 fs early | 0.12 |
| 0.02 ps | exact (`-A`) | 21 fs early | 0.053 |
| 0.01 ps | exact (`-A`) | 3.8 fs early | 0.023 |
| 0.005 ps | exact (`-A`) | 0.6 fs early | 0.019 |
| 0.001 ps | whole steps | 0.3 fs late | 0.018 |

## Circuits that decide by a hair

An AQFP gate decides by the sign of a small input current. If that current is almost zero when the
clock rises, the smallest change decides: another timestep, another compiler, or a bias
current that differs in the 13th digit. In the 32-bit adder this concerns 38 of the 396 output
bits: they are not the same in all of the five most accurate runs. No simulator can predict such
a bit, and noise would decide it in a chip. So it is worth looking for them: run the circuit at two or
three timesteps and compare the outputs.

The same holds for comparators near their threshold, and for pulses that arrive at a gate at
almost the same time.

## Check your own circuit

[`benchmarks/accuracy/timestep.py`](https://github.com/ZoomingGuy2/Josaic/blob/master/benchmarks/accuracy/timestep.py)
runs a netlist at several steps and prints a table like those above. It is a single file that needs
Python 3 and nothing else, and it writes nothing next to your netlist:

```sh
python3 timestep.py josim-cli my_circuit.cir
python3 timestep.py josim-cli my_circuit.cir --steps 0.25,0.1,0.05,0.01 -A
```

Choose the largest step whose error you can live with. Compare it with what matters in your
circuit, for example its setup and hold times. If the netlist has transmission lines, include a
step that divides their delays. Switch thermal noise off for this test, because a run with another
step draws other noise.

## How this was measured

- JoSIM 3.1.0 is the official Linux binary. Josaic was measured as version 0.1.0, the same simulator under its
  old name: the errors come from a build with GCC 16.2.1, the times from the Linux package for download. At the
  timesteps of the netlists both write the same files, byte for byte.
- The longest runs of Josaic (the multiply–accumulate unit at 0.01 ps, the 8-bit adder at 0.0025 ps and the AQFP adder at 0.02 to 0.0025 ps)
  were timed while other programs ran on other cores. Alone they are a few percent faster.
- The circuits are those of the [runtime table](performance.md#measured-results), printed
  at the same times in all runs. All times are for one performance core of an Intel Core i9-12900K at
  2.7 GHz.
- A pulse is timed where its trace passes half of the largest value of that trace, on a cubic
  through the four nearest samples. It counts if the trace rises from below 35 % to above 65 % of
  that value.
- The reference of the first two tables is the Josaic run at half of each circuit's smallest step (marked
  "reference" where the table has a column for it). Its own error makes the last number of each
  row about a quarter too small.
