# AQFP Sum 11 transmission-line accuracy benchmark

This benchmark shows the effect of the opt-in physical transmission-line delay
mode on a circuit with ideal lossless `T` elements. The four-junction AQFP
Sum 11 output-buffer testbench is a deliberately small extraction from the much
larger AQFP Sum 11 simulation. It preserves the point that produced the largest
current error when transmission-line delays were rounded in the full run, so
the worst-case line-rounding effect can be compared against a WRspice
physical-delay reference without simulating the full deck.

By default, JoSIM rounds each `T` line's `TD` to the nearest internal timestep.
`-A`/`--accuracy` (alias `--accurate-delays`) keeps the fractional delay.
Delays of one step or more interpolate accepted port history; sub-step delays
include the current-sample coupling implicitly. Default behavior remains rounded
for legacy compatibility and the fast reduced runtime.

## Files

- [`near_time_dense.cir`](near_time_dense.cir) — the four-junction AQFP Sum 11
  buffer-chain testbench.
- [`wrspice_physical_0p9765625fs.csv`](wrspice_physical_0p9765625fs.csv) —
  WRspice current trace with the original line delays and a 0.9765625 fs
  capture cap.
- [`wrspice_physical_0p9765625fs.cir`](wrspice_physical_0p9765625fs.cir) —
  the WRspice deck used for the reference.
- [`run_accuracy.py`](run_accuracy.py) — runs the default and accuracy modes,
  interpolates the reference onto the JoSIM samples, and prints the metrics below.

The WRspice reference was generated with WRspice 4.3.23 using adaptive Gear
integration (maximum order 2) and the original line delays. Halving the
capture cap from 1.953125 fs to 0.9765625 fs changed the edge current by
0.000337 µA, so this reference is converged at the quoted precision.

## Reproduction

From the repository root, with a built CLI:

```sh
python3 benchmarks/accuracy/run_accuracy.py build/dev/josim-cli
```

The equivalent direct runs are:

```sh
josim-cli -m -o rounded.csv benchmarks/accuracy/near_time_dense.cir
josim-cli -m -A -o accurate.csv benchmarks/accuracy/near_time_dense.cir
```

The benchmark is also registered as `regression::accuracy` in CTest. It verifies
that `--accuracy` and `--accurate-delays` match `-A`, and that the fractional
mode substantially reduces the WRspice error.

## Result

The benchmark evaluates the current at 3339 ps, the RMS difference over
3333–3344 ps, and the descending zero crossing. The current source is
`I(RSENSE)`.

| Mode | I(3339 ps) (µA) | Absolute error vs WRspice (µA) | RMS 3333–3344 ps (µA) | Descending crossing (ps) |
|---|---:|---:|---:|---:|
| Rounded (default) | 1.687913 | 1.626582 | 1.161801 | 3339.4693 |
| Fractional (`-A` / `--accuracy`) | 3.131098 | 0.183397 | 0.119333 | 3339.9759 |
| WRspice physical delay | 3.314495 | 0.000000 | 0.000000 | 3340.0254 |

The default row is the current fast reduced path with rounded delays. For
context, the stock JoSIM 3.1.0 rounded-delay result at this edge is 5.353546 µA
(2.039051 µA error). The rounded rows differ because JoSIM Turbo's reduced
solver changes arithmetic (including coupled-inductor reduction); the accuracy
flag addresses line-delay treatment, not that solver difference. The WRspice
physical-delay result is the target, and the fractional mode removes most of
the line-rounding error on this case.

The rounded result is also sensitive to the platform math library's sine
implementation; the table shows a build with the system vector sine. Builds
that use scalar sine can produce a different rounded edge while retaining the
same fractional result. The WRspice reference and fractional mode are stable
across platforms.

Larger AQFP decks contain thousands of ideal line elements with non-integer
`TD/h` values, which is why the accuracy option exists. Enabling it changes the
reduced sub-step matrix; the block runtime may use KLU for those blocks, so the
accuracy option can be slower on large line-heavy circuits. The default remains
rounded.
