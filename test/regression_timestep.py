"""The timestep check for users' netlists, benchmarks/accuracy/timestep.py."""

import importlib.util
import math
import os
import pathlib
import shutil
import subprocess
import sys
import tempfile
import unittest


BINARY = pathlib.Path(sys.argv.pop(1)).resolve()
ROOT = pathlib.Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "benchmarks" / "accuracy" / "timestep.py"
spec = importlib.util.spec_from_file_location("timestep", SCRIPT)
timestep = importlib.util.module_from_spec(spec)
spec.loader.exec_module(timestep)


def pulses(*centers):
    """Pulses of 1 mV and 2 ps at the given times in ps, sampled every 0.25 ps."""
    times = [0.25e-12 * k for k in range(801)]
    return ["time", "V(OUT)"], [times, [sum(1e-3 * math.exp(-((t * 1e12 - c) / 1.2) ** 2) for c in centers)
                                        for t in times]]


class Timestep(unittest.TestCase):
    def test_shift_and_missing_pulses(self):
        reference = pulses(50, 100, 150)
        for shift in (-1.4, -0.03, 0.001, 0.4):
            _, _, found, count, missing = timestep.compare(pulses(50, 100 + shift, 150), reference, 3e-12)
            self.assertAlmostEqual(found * 1e12, abs(shift), delta=0.002)
            self.assertEqual((count, missing), (3, 0))
        error, peak, _, count, missing = timestep.compare(pulses(50, 150), reference, 3e-12)
        self.assertEqual((count, missing), (3, 1))
        self.assertAlmostEqual(error["V"] / peak["V"], 1, delta=1e-6)

    def test_netlist_commands(self):
        with tempfile.TemporaryDirectory(prefix="timestep-") as folder:
            path = pathlib.Path(folder) / "netlist.cir"
            for text in (".tran 0.25p 1n\n.file out.csv\n.IV jj 300u iv.csv\n.print v(1)\n",
                         ".control\nTRAN 0.25p 1n 0 0.25p\nfile out.csv\niv jj 300u iv.csv\nprint v(1)\n.endc\n"):
                path.write_bytes(b"* 2 \xb5m, 4 \xc2\xb5m \x85\nR1 1 0 2\r\nI1 0 1 1m\n" + text.encode())
                lines, times, settle = timestep.split_netlist(path)
                self.assertEqual([round(t * 1e12, 9) for t in times], [0.25, 1000, 0, 0.25])
                self.assertEqual((lines.count(None), settle), (1, []))
                self.assertEqual(lines[0].encode("latin-1"), b"* 2 \xb5m, 4 \xc2\xb5m \x85")
                self.assertEqual(lines[1:3], ["R1 1 0 2", "I1 0 1 1m"])
                self.assertFalse([line for line in lines if line and ("out.csv" in line or "iv.csv" in line)])

    def test_real_netlist(self):
        with tempfile.TemporaryDirectory(prefix="timestep-") as folder:
            path = pathlib.Path(folder) / "jtl.cir"
            shutil.copy(ROOT / "test" / "ex_jtl_basic.cir", path)
            result = subprocess.run([sys.executable, "-B", str(SCRIPT), str(BINARY), str(path), "-A",
                                     "--steps", "0.25,0.125,0.03125"], capture_output=True, encoding="utf-8",
                                    env={**os.environ, "PYTHONIOENCODING": "utf-8"}, timeout=60)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertEqual([item.name for item in pathlib.Path(folder).iterdir()], ["jtl.cir"])
        rows = [[cell.strip() for cell in line.strip("|\n ").split("|")] for line in result.stdout.splitlines()[2:]]
        self.assertEqual([row[:2] for row in rows], [["0.25 ps", "default"], ["0.125 ps", "default"],
                         ["0.03125 ps", "default"], ["0.25 ps", "-A"], ["0.125 ps", "-A"]])
        self.assertEqual(rows[2][3], "reference")
        shifts = {(row[1], row[0]): float(row[5].split()[0]) for row in rows if row[3] != "reference"}
        self.assertTrue(all(row[7] == "0" for row in rows if row[3] != "reference"))
        for run in ("default", "-A"):  # second order: a factor of four, a little more against this reference
            self.assertTrue(3 < shifts[run, "0.25 ps"] / shifts[run, "0.125 ps"] < 6, shifts)


if __name__ == "__main__":
    unittest.main()
