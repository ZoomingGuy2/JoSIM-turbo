# Time and memory benchmark

`measure_memory.py` runs JoSIM 3.1.0 and Josaic on the same netlists and compares the
time of the whole run, the peak memory and the output files. The script and its tables still call Josaic by its
old name, Turbo. The results are on the page [runtime and memory](../../docs/performance.md#measured-results);
the records of every single run are in [results.json](results.json).

## Repeat it

You need Linux, Python 3.10 or newer and the official
[JoSIM 3.1.0 binary](https://github.com/JoeyDelp/JoSIM/releases/tag/v3.1.0). Without `--case`
the script runs the three public circuits:

```sh
python3 benchmarks/memory/measure_memory.py \
  --stock /path/to/JoSIM-v3.1.0-linux-x64-rhel6/bin/josim-cli \
  --turbo build/dev/josim-cli \
  --repeats 5
```

Use `--case` for your own circuits:

```sh
python3 benchmarks/memory/measure_memory.py \
  --stock /path/to/josim-cli --turbo build/dev/josim-cli \
  --case my_adder=/path/to/adder.cir --case my_mux=/path/to/mux.cir \
  --json my_results.json
```

| Option | Meaning |
|---|---|
| `--repeats N` | runs of each program per circuit; they take turns, and the table gives medians |
| `--stock-repeats N` | fewer runs of JoSIM 3.1.0, for long circuits; 0 leaves it out |
| `--cpu N` | the core for all runs |
| `--keep DIRECTORY` | keep the output files |
| `--json FILE` | write all measurements |

The script copies the netlist, the other `*.cir` files next to it and a directory
`subcircuits/` to a temporary place and runs both programs there. Netlists that include files
from elsewhere have to be collected in one directory first.

## Reliable times

- Leave the computer alone while the script runs. A second program on the same core, or on
  its other hardware thread, can double the time.
- Watch the clock. The script counts the cycles of each run and prints the mean clock. If it differs between
  the two programs, the times cannot be compared. On Linux the kernel must allow the counter
  (`kernel.perf_event_paranoid` at most 2); without it the clock is left out.
- To fix the clock, set the governor to `performance` and limit the highest frequency to a value that
  the processor can hold.

## What the script measures

- *Time* runs from the start of the process to its end, including the netlist and the CSV file.
- *Memory* is the peak resident memory, `ru_maxrss` from `wait4`.
- *Largest difference* is the largest difference between the two output files over all values, for each unit,
  matched by column name and time. "byte-identical" means that the files are the same.

The complete AQFP adder needs about 26 GiB of memory with JoSIM 3.1.0.
