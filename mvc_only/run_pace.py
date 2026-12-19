"""Run the MVC-only executable and compare completed answers with PACE references."""
import argparse
import csv
import hashlib
import os
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import re
import subprocess
import tempfile
import time

ROOT = Path(__file__).resolve().parent
PROJECT = ROOT.parent


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ids", nargs="*", type=int)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--timeout", type=int, default=1800, help="wall-clock seconds per graph")
    parser.add_argument("--data", type=Path, default=PROJECT / "dataset/pace2019_track1_vc_exact_all")
    parser.add_argument("--reference", type=Path, default=PROJECT / "pace_results.csv")
    parser.add_argument("--engine", type=Path, default=ROOT / "bin" / ("mvc_only.exe" if os.name == "nt" else "mvc_only"))
    parser.add_argument("--output", type=Path, default=ROOT / "pace_mvc_only.csv")
    parser.add_argument("--resume-from", type=Path, help="reuse verified rows from an earlier CSV for this executable and dataset")
    args = parser.parse_args()
    if args.workers <= 0 or args.timeout <= 0 or any(i < 1 or i > 200 for i in args.ids):
        parser.error("Use IDs from 1 to 200 and positive time and worker limits.")
    engine = args.engine.resolve()
    engine_hash = sha256(engine)
    with args.reference.open(newline="") as stream:
        reference = {row["graph"]: row for row in csv.DictReader(stream)}
    cached = {}
    if args.resume_from:
        with args.resume_from.open(newline="") as stream:
            for row in csv.DictReader(stream):
                if row.get("status") != "verified" or row.get("engine_sha256") != engine_hash:
                    continue
                try:
                    reusable = (int(row["nodes"]) >= 0 and 0 <= float(row["seconds"]) <= args.timeout
                                and row["detail"] == "" and int(row["limit_seconds"]) > 0)
                except (KeyError, ValueError, TypeError):
                    continue
                if reusable:
                    cached[row["graph"]] = row

    def solve(number):
        graph = (args.data / f"vc-exact_{number:03}.gr").resolve()
        row = dict(graph=graph.stem, status="error", optimum="", nodes="", seconds="",
                   limit_seconds=args.timeout, engine_sha256=engine_hash, input_sha256="", detail="")
        start = time.monotonic()
        try:
            row["input_sha256"] = sha256(graph)
            prior = cached.get(graph.stem)
            expected = reference[graph.stem]
            if (prior and prior["input_sha256"] == row["input_sha256"] == expected["input_sha256"]
                    and prior["optimum"] == expected["minimum_vertex_cover"]):
                return {key: prior[key] for key in row}
            with tempfile.TemporaryDirectory() as work:
                run = subprocess.run([engine, "-f", graph], cwd=work, capture_output=True,
                                     text=True, check=True, timeout=args.timeout)
            size = re.search(r"^Size of minimum vertex cover: (\d+)$", run.stdout, re.M)
            nodes = re.search(r"^MVC_TREE nodes=(\d+)$", run.stderr, re.M)
            if not size or not nodes:
                raise ValueError("Missing optimum or node count in solver output")
            if row["input_sha256"] != expected["input_sha256"]:
                raise ValueError("Input hash differs from reference")
            if int(size[1]) != int(expected["minimum_vertex_cover"]):
                raise ValueError(f"Returned {size[1]}, expected {expected['minimum_vertex_cover']}")
            row.update(status="verified", optimum=int(size[1]), nodes=int(nodes[1]))
        except subprocess.TimeoutExpired:
            row["status"] = "timeout"
        except (OSError, KeyError, ValueError, subprocess.CalledProcessError) as error:
            row["detail"] = str(error)
        row["seconds"] = round(time.monotonic() - start, 3)
        return row

    ids = list(dict.fromkeys(args.ids)) or list(range(1, 201))
    with args.output.open("x", newline="") as stream, ThreadPoolExecutor(args.workers) as pool:
        writer = None
        verified = 0
        futures = [pool.submit(solve, number) for number in ids]
        for completed, future in enumerate(as_completed(futures), 1):
            row = future.result()
            if writer is None:
                writer = csv.DictWriter(stream, fieldnames=row.keys())
                writer.writeheader()
            writer.writerow(row)
            stream.flush()
            verified += row["status"] == "verified"
            print(f"[{completed}/{len(ids)}] {row['graph']} {row['status']} "
                  f"in {row['seconds']}s ({verified} verified)", flush=True)
    print(f"{verified}/{len(ids)} verified. Results in {args.output}")
    return int(verified != len(ids))


if __name__ == "__main__":
    raise SystemExit(main())
