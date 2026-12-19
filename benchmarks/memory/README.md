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
  --json benchmarks/memory/results.json
```

The two repository circuits are used when `--case` is omitted. The larger
benchmark decks are supplied explicitly:

```sh
python3 benchmarks/memory/measure_memory.py \
  --stock /path/to/josim-cli \
  --turbo build/release-beta-local/josim-cli \
  --case mux=/path/to/sample.cir \
  --case mac_mcm=/path/to/MAC_MCM_testbench.cir \
  --repeats 3
```

## Measured results

Host: Arch Linux x86-64, Intel Core i9-12900K, GCC 16.2.1, CMake 4.5.1.
Stock binary SHA-256: `62b3c43fbea1ebb57e3685f52f0124e6d0f7b35901dac1a7a5c3efa2a622a6f8`
(the official JoSIM 3.1.0 Linux x64 archive). Turbo was built in Release mode
with the default system allocator and no PGO. Each entry is the median of three
paired runs; RSS is `ru_maxrss` in MiB.

| Circuit | Stock RSS | Turbo RSS | RSS reduction | End-to-end speedup |
|---|---:|---:|---:|---:|
| 1,060-junction MUX testbench | 37.19 MiB | 28.50 MiB | 23.4% | 15.51× |
| 4-bit Kogge–Stone adder | 66.64 MiB | 49.02 MiB | 26.4% | 8.74× |
| JTL string | 48.03 MiB | 45.86 MiB | 4.5% | 10.43× |
| 5,672-junction MAC MCM | 140.93 MiB | 125.02 MiB | 11.3% | 10.54× |

The complete per-run records are in [results.json](results.json). The MUX
output is byte-identical to stock; all 43 CTest targets pass. See the main
[README](../../README.md#memory-wins) for the implemented memory tricks and
limits.
