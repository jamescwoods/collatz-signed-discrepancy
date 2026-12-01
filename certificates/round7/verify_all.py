"""Rerun every recorded exact check in a clean Python process. Standard library only."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def verify(script):
    run = subprocess.run([sys.executable, str(script)], cwd=HERE, capture_output=True,
                         env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1"})
    if run.returncode:
        raise RuntimeError(f"{script.name} failed:\n{run.stderr.decode()}")
    if run.stdout != script.with_suffix(".out").read_bytes():
        raise RuntimeError(f"{script.name} output differed from its recorded certificate.")
    return script.name


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    scripts = [p.with_suffix(".py") for p in sorted(HERE.glob("*.out"))]
    if not scripts:
        raise RuntimeError("No recorded certificates in this directory")
    with ThreadPoolExecutor(args.jobs) as pool:
        for name in pool.map(verify, scripts):
            print(name, "passed", flush=True)
    print(f"All {len(scripts)} recorded outputs reproduced exactly.")
