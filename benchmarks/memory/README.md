# Peak-memory benchmark

`measure_memory.py` compares the official upstream JoSIM 3.1.0 CLI with a
JoSIM Turbo CLI. It measures peak resident memory and end-to-end time for the
same netlist, timestep, worker count (one), and `-m -V 1` settings.

The script is Linux-specific: it uses `wait4` to obtain each child's
`ru_maxrss`, and it pins both binaries to the same logical CPU by default.
A run uses three paired repetitions, alternating stock/Turbo order. Both
binaries receive the same output filename pattern in a temporary copied
working directory. The harness copies the deck, sibling `*.cir` files and an
optional `subcircuits/` directory; external decks with other relative includes
need a custom staging directory.

## Reproduce

```sh
python3 benchmarks/memory/measure_memory.py \
  --stock /path/to/JoSIM-v3.1.0-linux-x64-rhel6/bin/josim-cli \
  --turbo build/release-beta-local/josim-cli \
  --repeats 3 \
  --case ksa4bit=test/ex_ksa4bit.cir \
  --case jtl_string=test/ex_jtl_string.cir \
  --case gen_pp_ipht=test/ex_gen_pp_ipht.cir \
  --json benchmarks/memory/results.json
```

The three repository circuits are used when `--case` is omitted. The larger
benchmark decks are supplied explicitly:

```sh
python3 benchmarks/memory/measure_memory.py \
  --stock /path/to/josim-cli \
  --turbo build/release-beta-local/josim-cli \
  --case mux=/path/to/sample.cir \
  --case mac_mcm=/path/to/MAC_MCM_testbench.cir \
  --case ksa8bit=/path/to/pcl-ksa8/voltage-2b7oPl/adder.cir \
  --case aqfp_full=/path/to/JoSim_testbench.cir \
  --repeats 3
```

The full 3.587 ns AQFP deck needs about 26 GiB RSS under stock JoSIM; make sure
the host has enough memory and swap before running that case. The recorded
full-AQFP stock figures below come from a completed archived stock run; the
reduced-path Turbo peak is the median of three current runs, while the `-r`
Turbo row is one run. The other rows are paired stock/Turbo runs; the 8-bit KSA
stock row is one archived voltage-deck run and its Turbo row is the median of
three.

## Measured results

Host: Arch Linux x86-64, Intel Core i9-12900K, GCC 16.2.1, CMake 4.5.1.
Stock binary SHA-256: `62b3c43fbea1ebb57e3685f52f0124e6d0f7b35901dac1a7a5c3efa2a622a6f8`
(the official JoSIM 3.1.0 Linux x64 archive). Turbo was built in Release mode
with the default system allocator and no PGO. RSS is `ru_maxrss` in MiB.

| Circuit | Stock RSS | Turbo RSS | RSS reduction | End-to-end speedup | Accuracy vs stock |
|---|---:|---:|---:|---:|---|
| 1,060-junction MUX testbench | 36.97 MiB | 22.80 MiB | 38.3% | 15.47× | byte-identical |
| 8-bit PCL Kogge–Stone adder | 140.86 MiB | 102.87 MiB | 27.0% | 14.93× | 1 × 10⁻¹⁰ V |
| 4-bit Kogge–Stone adder | 65.15 MiB | 31.96 MiB | 50.9% | 8.86× | 1 × 10⁻¹² V |
| JTL string | 47.61 MiB | 27.55 MiB | 42.1% | 10.29× | 1 × 10⁻¹⁶ V |
| gen_pp_ipht | 87.30 MiB | 45.00 MiB | 48.5% | 8.77× | 1 × 10⁻¹² V |
| 5,672-junction MAC MCM | 141.08 MiB | 69.85 MiB | 50.5% | 10.59× | 1 × 10⁻¹³ V |
| 32-bit AQFP KSA, 3.587 ns (reduced)* | 26,546.96 MiB | 274.40 MiB | 99.0% | 9.34× | 3.70 × 10⁻⁶ A |
| 32-bit AQFP KSA, 3.587 ns (`-r`) | 26,546.96 MiB | 26,030.54 MiB | 1.9% | 1.56× | byte-identical |

The complete per-run records are in [results.json](results.json). The MUX
output is byte-identical to stock. The 8-bit KSA accuracy column is measured on
the voltage-output validation deck. The full-AQFP reduced path has a maximum
current error of 3.70 × 10⁻⁶ A on this deck; the `-r` path is byte-identical to
stock but still uses about 26 GiB.

\* The huge full-AQFP reduction is dominated by stock JoSIM retaining
unrequested internal histories for all 7,517 ideal transmission lines; stock
and `-r` keep roughly 30,000 line histories at 114,796 samples, or about 26
GiB. The CLI block runtime keeps only requested traces and bounded delay
buffers, so this is primarily stock JoSIM's unoptimized handling of ideal
transmission lines, not the new compact component-storage changes. All 43 CTest targets pass. See the
main [README](../../README.md#memory-wins) for the implemented memory tricks
and limits.
