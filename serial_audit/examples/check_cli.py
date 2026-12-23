"""Launch all five installed commands. Run from a clean copy of the examples."""
from pathlib import Path
import subprocess
import sys
import numpy as np
import pandas as pd
import serial_audit as sa

exe = Path(sys.executable).parent / ("serial-audit.exe" if sys.platform == "win32" else "serial-audit")
if not exe.is_file():
    raise FileNotFoundError("Activate the virtual environment that contains the console command.")


def run(*args):
    print("serial-audit", *args, flush=True)
    subprocess.run([str(exe), *args], check=True)


run("--version")
matrix = ["--meta", "meta.tsv", "--t1", "t1.tsv", "--t2", "t2.tsv"]
run("decompose", *matrix, "--refs", "EPCAM", "KRT8", "KRT18", "KRT19", "--out", "decomp")
run("bound", "blind.tsv", "partial")
run("budget", "budget.tsv", "fixed", "--budget", "0", "1", "2")
run("interval", *matrix, "--exclude", "2", "--out", "rank")
run("visit-log", "visit_log.tsv", "--out", "flow.tsv")
detail = pd.read_table("decomp/features.tsv")
z = detail[(detail.population == "common") & (detail.visit == "paired")].set_index("feature")
expected = pd.read_table("expected_cells.tsv", index_col=0)
np.testing.assert_array_equal(z.index, expected.index)
np.testing.assert_allclose(z[["A", "B", "C", "D"]], expected, atol=1e-11, rtol=0)
reference = pd.read_table("decomp/reference.tsv")
ref = reference[(reference.population == "common") &
                (reference.visit == "paired") & (reference.scale == "whole")]
np.testing.assert_allclose(ref[["genes", "m_low", "m_high", "R_matched", "R_unstratified"]],
                           [[3, 4, 4, 1.254990039801113, 1.344742850262954]], rtol=0, atol=1e-11)
np.testing.assert_array_equal(pd.read_table("partial/features.tsv").guaranteed,
                              ["positive", "unresolved", "negative"])
np.testing.assert_equal(pd.read_table("partial/summary.tsv").feasible_lists.item(), 4)
fixed = pd.read_table("fixed/budget.tsv")
np.testing.assert_array_equal(fixed.lower, [1, 4, 8])
np.testing.assert_array_equal(fixed.upper, fixed.lower)
np.testing.assert_array_equal(fixed.unresolved, [0, 0, 0])
np.testing.assert_equal(pd.read_table("rank/support.tsv").valid.item(), 3)
np.testing.assert_allclose(pd.read_table("rank/bounds.tsv").iloc[0, 1:].to_numpy(float),
                           [4.75, 23/3], atol=1e-10, rtol=0)
stages = pd.read_table("flow.tsv")
np.testing.assert_array_equal(stages[(stages.visit == "pair") & (stages.outcome == "all")].passed,
                              [12, 11, 10, 8])
np.testing.assert_equal(len(stages), 48)
np.testing.assert_equal(sa.__version__, "1.5.0")
print("PASS five console commands and numeric output checks.")
