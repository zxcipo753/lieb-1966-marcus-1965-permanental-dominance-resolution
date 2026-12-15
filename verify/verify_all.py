#!/usr/bin/env python3
"""Run all three complete certificates locally, from any working directory."""
import os
from pathlib import Path
import subprocess
import sys


def main():
    if sys.version_info < (3, 9):
        raise SystemExit("Python 3.9 or newer is required for the cubic certificate.")
    root = Path(__file__).resolve().parent
    env = dict(os.environ, PYTHON=sys.executable)
    # The cubic shell driver invokes python3 by name.
    env["PATH"] = os.path.dirname(sys.executable) + os.pathsep + os.environ.get("PATH", "")
    jobs = (
        ("a3", ["/bin/sh", "verify.sh"]),
        ("a2", ["/bin/sh", "verify.sh"]),
        ("a4", [sys.executable, "-I", "-B", "-W", "error", "verify.py"]),
    )
    for folder, command in jobs:
        print("Running full certificate for block order " + folder[1:], flush=True)
        subprocess.run(command, cwd=root / folder, check=True, env=env)
    print("PASS all three block orders, all finite checks", flush=True)


if __name__ == "__main__":
    main()
