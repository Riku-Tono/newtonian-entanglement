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
    ("multiscale/harmonic_checks.py", "multiscale/harmonic-results.txt"),
    ("multiscale/harmonic_midpoint_checks.py", "multiscale/harmonic-midpoint-results.txt"),
    ("multiscale/harmonic_gram_checks.py", "multiscale/harmonic-gram-results.txt"),
    ("multiscale/harmonic_endpoint_checks.py", "multiscale/harmonic-endpoint-results.txt"),
    ("multiscale/harmonic_return_checks.py", "multiscale/harmonic-return-results.txt"),
    ("multiscale/universality_checks.py", "multiscale/universality-results.txt"),
    ("multiscale/many_checks.py", "multiscale/many-results.txt"),
    ("multiscale/typicality_checks.py", "multiscale/typicality-results.txt"),
    ("multiscale/information_checks.py", "multiscale/information-results.txt"),
    ("multiscale/universal_checks.py", "multiscale/universal-results.txt"),
    ("multiscale/kepler_checks.py", "multiscale/kepler-results.txt"),
    ("multiscale/obstruction_checks.py", "multiscale/obstruction-results.txt"),
    ("multiscale/gaussian_swap_checks.py", "multiscale/gaussian-swap-results.txt"),
    ("review/gaussian_swap_audit.py", "review/gaussian-swap-audit-results.txt"),
    ("review/gaussian_tail_audit.py", "review/gaussian-tail-audit-results.txt"),
    ("multiscale/gaussian_divergence_checks.py", "multiscale/gaussian-divergence-results.txt"),
    ("multiscale/gaussian_slow_checks.py", "multiscale/gaussian-slow-results.txt"),
    ("multiscale/gaussian_slow_rigidity.py", "multiscale/gaussian-slow-rigidity-results.txt"),
    ("multiscale/gaussian_arith_rank.py", "multiscale/gaussian-arith-rank-results.txt"),
    ("multiscale/gaussian_arith_checks.py", "multiscale/gaussian-arith-check-results.txt"),
    ("multiscale/three_way_checks.py", "multiscale/three-way-results.txt"),
    ("review/three_way_proof_checks.py", "review/three-way-proof-results.txt"),
    ("review/three_way_log_check.py", "review/three-way-log-results.txt"),
    ("review/three_way_rotation_check.py", "review/three-way-rotation-results.txt"),
)
NUMBER = re.compile(r"(?<!\w)[+-]?\d+(?:\.\d*)?(?:[eE][+-]?\d+)?")


def report_rows(report):
    # A version banner and a shell exit status occur in the original transcript.
    report = re.sub(r"^Python [\d.]+ NumPy [\d.]+\s*\n", "", report)
    report = report.strip().removesuffix("exit code=0")
    # A NumPy vector may wrap differently between terminals.
    report = re.sub(r"\[[^\]]+\]", lambda m: " ".join(m[0].split()), report)
    return [" ".join(line.split()) for line in report.splitlines() if line.strip()]


def rank_report(report, factor):
    # An SVD gives a candidate left inverse. Different BLAS backends can
    # round it to different integers. Check each certificate independently.
    witness = re.search(
        r"^Integer residual infinity norm (\d+)\n"
        r"Integer left multiplier infinity norm (\d+)\n"
        r"Certified residual <= (\d+)/(\d+) \((\S+)\)$",
        report, re.MULTILINE,
    )
    if witness is None:
        raise ValueError("Missing rank certificate")
    residual, norm, num, den = map(int, witness.groups()[:4])
    if not (0 < num == residual + factor * norm < den):
        raise ValueError("Invalid rank certificate")
    if witness[5] != f"{num / den:.5e}":
        raise ValueError("Incorrect rank certificate decimal")
    return report[:witness.start()] + f"Certified residual < 1, denominator {den}" + report[witness.end():]


def compare(actual, reference, script=""):
    factors = {
        "multiscale/gaussian_slow_rigidity.py": 288 * 8,
        "multiscale/gaussian_arith_rank.py": 80 * 80064,
    }
    if script in factors:
        actual = rank_report(actual, factors[script])
        reference = rank_report(reference, factors[script])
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
        pairs = zip(NUMBER.findall(row), NUMBER.findall(ref), strict=True)
        for column, (x, y) in enumerate(pairs):
            # Counts in the finite grid can exceed 10^11. Compare them exactly.
            if y.lstrip("+-").isdigit():
                matches = x == y
            else:
                tol = atol
                # Only the residuals are sensitive to the linear algebra backend.
                if script.endswith("many_checks.py") and column == 3 and re.match(r"^0\.\d{3} [123] ", ref):
                    tol = 1e-10  # leakage, independently bounded by the diagnostic
                elif script.endswith("universality_checks.py") and "e-" in y and float(y) < 1e-10:
                    tol = 1e-9  # direct and symplectic errors
                # Dividing by u^3 amplifies BLAS roundoff for small u.
                # Only the midpoint error/u^3 and Gram s2/u^3 columns vary.
                if re.match(r"^\d+\.\d{2} -?\d+\.\d{2} 0\.\d{7} ", ref):
                    if (script.endswith("harmonic_midpoint_checks.py") and column == 4 or
                            script.endswith("harmonic_gram_checks.py") and column == 5):
                        tol = 1.1e-7
                matches = isclose(float(x), float(y), rel_tol=1e-7, abs_tol=tol)
            if not matches:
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
        # Match direct script execution for imports shared by the checks.
        sys.path.insert(0, str((ROOT / script).parent))
        try:
            with redirect_stdout(output):
                # The exchange-lemma audit has a combined two-script transcript.
                if script == "review/gaussian_swap_audit.py":
                    for path in (script, "review/gaussian_swap_jets.py"):
                        print("python -B", path)
                        runpy.run_path(str(ROOT / path), run_name="__main__")
                else:
                    runpy.run_path(str(ROOT / script), run_name="__main__")
        finally:
            sys.path.pop(0)
            print(output.getvalue(), end="")
        compare(output.getvalue(), (ROOT / reference).read_text(encoding="utf-8-sig"), script)
        print(f"PASS  {reference}")
    print(f"\nPASS  {len(CHECKS)}/{len(CHECKS)}")


if __name__ == "__main__":
    main()
