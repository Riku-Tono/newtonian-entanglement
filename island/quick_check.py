"""Run a small, independent selection of the island diagnostics."""
from pathlib import Path
import os
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
CASES = (
    ("previous/newton/check_hp.py",),
    ("previous/newton/two_uses.py",),
    ("previous/newton/angle_check.py",),
    ("previous/newton/phase_check.py",),
    ("identities.py",),
    ("flag_upper.py",),
    ("adaptive/verify.py", "5"),
    ("fisher_tree.py", "1", "2", "3"),
    ("analytic/spectral.py",),
    ("HP-All/compression_checks.py",),
    ("HP-Next/binomial_check.py",),
    ("HP-Next/sanity.py",),
    ("HP-Next/adaptive/opp_upper.py",),
    ("HP-Next/analytic/bounds.py",),
)


def main():
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
        sys.exit("Keep assertions on. Remove -O and unset PYTHONOPTIMIZE.")
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               MKL_NUM_THREADS="1", PYTHONUTF8="1")
    for file, *args in CASES:
        path = ROOT / file
        print("---", file, *args, flush=True)
        # Keep imports local to each paper. Different papers use the same
        # module names, and some scripts locate inputs by working directory.
        check = subprocess.run(
            [sys.executable, "-B", path.name, *args],
            cwd=path.parent, env=env, capture_output=True, encoding="utf-8",
            creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
        )
        print(check.stdout, end="", flush=True)
        if check.stderr:
            print(check.stderr, file=sys.stderr, end="", flush=True)
        check.check_returncode()
    print(f"PASS  {len(CASES)}/{len(CASES)} island quick checks")


if __name__ == "__main__":
    main()
