"""Replay the finite inequalities in Appendices A to E, stopping on failure.

Run this script with assertions enabled. See VERIFICATION.md for the arithmetic
assumptions and the parts of the proof that require mathematical review.
"""

from pathlib import Path
import subprocess
import sys

CHECKS = (
    "sixglobal",  # A
    "lower",  # B
    "interior5",  # C
    "young43",  # D.1
    "fiveslopes",  # D.2
    "centerstar",  # D.3
    "price",  # E.2
    "angularfive",  # E.2
)


def main():
    if not __debug__:
        raise RuntimeError("Run Python without -O, -OO or PYTHONOPTIMIZE.")
    root = Path(__file__).resolve().parent
    for name in CHECKS:
        script = root / (name + ".py")
        print("Running", script.name, flush=True)
        subprocess.run([sys.executable, "-B", str(script)], cwd=root, check=True)
    print("All listed finite checks passed.")


if __name__ == "__main__":
    main()
