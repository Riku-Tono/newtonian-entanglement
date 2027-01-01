"""Run the diagnostics and compare their reports with the saved values."""
from contextlib import redirect_stdout
from io import StringIO
from math import isclose
import os
from pathlib import Path
import re
import runpy
import sys

ROOT = Path(__file__).resolve().parent
CHECKS = (
    ("multiscale/finite_checks.py", "multiscale/finite-results.txt"),
    ("log/verification/entropy_checks.py", "log/verification/entropy-results.txt"),
    ("review/independent_checks.py", "review/independent-results.txt"),
    ("multiscale/noise_checks.py", "multiscale/noise-results.txt"),
)
NUMBER = re.compile(r"(?<!\w)[+-]?\d+(?:\.\d*)?(?:[eE][+-]?\d+)?")


def report_rows(report):
    # A version banner and a shell exit status occur in the original transcript.
    report = re.sub(r"^Python [\d.]+ NumPy [\d.]+\s*\n", "", report)
    report = report.strip().removesuffix("exit code=0")
    # A NumPy vector may wrap differently between terminals.
    report = re.sub(r"\[[^\]]+\]", lambda m: " ".join(m[0].split()), report)
    return [" ".join(line.split()) for line in report.splitlines() if line.strip()]


def compare(actual, reference):
    rows, expected = map(report_rows, (actual, reference))
    if len(rows) != len(expected):
        raise ValueError(f"got {len(rows)} report rows, expected {len(expected)}")
    for row, ref in zip(rows, expected):
        if NUMBER.sub("#", row) != NUMBER.sub("#", ref):
            raise ValueError(f"report format differs\n  expected {ref}\n  observed {row}")
        # Diagnostics close to machine precision vary by BLAS and platform.
        atol = 1e-12
        if "symplectic residual" in ref:
            atol = 1e-8
        elif "Circular orbit" in ref:
            atol = 1e-9
        elif "J64-J128" in ref:
            atol = 5e-12
        elif re.match(r"^\d+ \d+\.\d{6} ", ref):
            atol = 1.1e-6  # last printed decimal of the finite-model tables
        for x, y in zip(NUMBER.findall(row), NUMBER.findall(ref), strict=True):
            if not isclose(float(x), float(y), rel_tol=1e-7, abs_tol=atol):
                raise ValueError(f"expected {y}, observed {x}\n  {row}")


def main():
    if not __debug__:
        sys.exit("Assertions disabled. Remove -O and unset PYTHONOPTIMIZE.")
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"
    import numpy
    import scipy

    print(f"Python {sys.version.split()[0]}   NumPy {numpy.__version__}   SciPy {scipy.__version__}")
    for script, reference in CHECKS:
        print(f"\n--- {script} ---", flush=True)
        output = StringIO()
        try:
            with redirect_stdout(output):
                runpy.run_path(str(ROOT / script), run_name="__main__")
        finally:
            print(output.getvalue(), end="")
        compare(output.getvalue(), (ROOT / reference).read_text(encoding="utf-8-sig"))
        print(f"PASS  {reference}")
    print(f"\nPASS  {len(CHECKS)}/{len(CHECKS)}")


if __name__ == "__main__":
    main()
