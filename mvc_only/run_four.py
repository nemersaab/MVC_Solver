"""Run the four former timeouts concurrently and save their actual cover vertices."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT/"replay",
                        help="Create a new directory for witnesses and results")
    parser.add_argument("--workers", type=int, choices=range(1,5), default=4)
    dest_args = parser.parse_args()
    dest = dest_args.output.resolve()
    dest.mkdir(exist_ok=False, parents=True)

    def solve(i):
        graph = f"vc-exact_{i:03}"
        target = dest / (graph+".sol")
        output = dest / (graph+".csv")
        env = dict(os.environ, MVC_WITNESS=str(target))
        subprocess.run([sys.executable, ROOT/"run_pace.py", str(i), "--output", output],
                       env=env, check=True)
        if not target.is_file():
            raise RuntimeError(f"Missing witness for {graph}")
        with output.open(newline="") as stream:
            return next(csv.DictReader(stream))

    with ThreadPoolExecutor(dest_args.workers) as pool:
        rows = list(pool.map(solve,[16,40,161,183]))
    with (dest/"results.csv").open("x",newline="") as stream:
        writer = csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
