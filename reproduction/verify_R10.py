"""Verify the complete numerical archive and optionally execute the checked example."""
import argparse
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def main():
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native-example", action="store_true",
                        help="also compile and run the checked Apple Silicon example")
    args = parser.parse_args()
    checks = ["verify_R9.py", "verify_R4.py", "work/experiments/rev10/timing/check.py"]
    if args.native_example:
        checks.append("work/experiments/rev10/driver/run.py")
    for path in checks:
        print(f"Checking {path}", flush=True)
        subprocess.run([sys.executable, "-B", path], cwd=ROOT, check=True)
    print("R10 checks passed. No timing trials were run.")


if __name__ == "__main__":
    main()
