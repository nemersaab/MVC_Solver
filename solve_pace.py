"""Run the single-tree CPU MVC solver on the PACE dataset."""
import argparse
import csv
import hashlib
import json
import os
import re
import subprocess
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "dataset/pace2019_track1_vc_exact_all"
OUT = ROOT / "mvc_only" / "verified_results"
ENGINE = ROOT / "mvc_only" / "bin" / ("mvc_only.exe" if os.name == "nt" else "mvc_only")
TIMEOUT = 30 * 60

def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def atomic_json(path, record):
    with tempfile.NamedTemporaryFile(mode="w", dir=path.parent, delete=False) as stream:
        json.dump(record, stream)
        name = stream.name
    os.replace(name, path)


def solve_one(i, fresh=False, engine_hash=None):
    path = DATA / f"vc-exact_{i:03}.gr"
    OUT.mkdir(exist_ok=True)
    dest = OUT / (path.stem + ".json")
    input_hash = digest(path)
    engine_hash = engine_hash or digest(ENGINE)
    if not fresh and dest.exists():
        row = json.loads(dest.read_text())
        if row["sha256"] == input_hash and row["engine_sha256"] == engine_hash:
            return row
    print(f"Starting {path.stem}", flush=True)
    started = time.monotonic()
    with tempfile.TemporaryDirectory() as directory:
        run = subprocess.run(
            [ENGINE, "-f", path],
            cwd=directory,
            capture_output=True,
            text=True,
            check=True,
            timeout=TIMEOUT
        )
    value = int(re.search(r"^Size of minimum vertex cover: (\d+)$", run.stdout, re.M)[1])
    nodes = int(re.search(r"^MVC_TREE nodes=(\d+)$", run.stderr, re.M)[1])
    with (ROOT / "pace_results.csv").open() as stream:
        reference = next(r for r in csv.DictReader(stream) if r["graph"] == path.stem)
    if input_hash != reference["input_sha256"] or value != int(reference["minimum_vertex_cover"]):
        raise ValueError(f"{path.stem}: input or optimum mismatch, returned {value}")
    row = dict(graph=path.name, sha256=input_hash, engine_sha256=engine_hash,
               lower=value, upper=value, nodes=nodes, seconds=round(time.monotonic()-started, 3),
               method="single MVC tree", reference_checked=True)
    atomic_json(dest, row)
    print(f"{path.stem}: optimum {value}, {nodes} MVC nodes", flush=True)
    return row


def batch(ids, workers, fresh):
    OUT.mkdir(exist_ok=True)
    # The OS releases this lock on process exit, including an interrupted run.
    with (OUT / ("batch-" + digest(ENGINE)[:16] + ".lock")).open("a+b") as lock:
        lock.seek(0)
        if os.name == "nt":
            import msvcrt
            try:
                msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
            except OSError:
                print("A batch is already active.", flush=True)
                return
        else:
            import fcntl
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                return
        build = digest(ENGINE)
        def work(i):
            try:
                solve_one(i, fresh, build)
                return True

            except subprocess.TimeoutExpired:
                print(
                    f"TIMEOUT vc-exact_{i:03}: exceeded {TIMEOUT / 60:.0f} minutes",
                    flush=True
                )
                return False

            except Exception as error:
                print(f"FAILED vc-exact_{i:03}: {error}", flush=True)
                return False
        with ThreadPoolExecutor(workers) as pool:
            success = list(pool.map(work, ids))
        if not all(success):
            raise SystemExit(1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ids", nargs="*", type=int)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--fresh", action="store_true", help="recompute completed unified results")
    args = parser.parse_args()
    ids = args.ids or sorted(range(1,201), key=lambda i: (DATA / f"vc-exact_{i:03}.gr").stat().st_size)
    if any(i < 1 or i > 200 for i in ids) or args.workers < 1:
        parser.error("Expected graph IDs 1-200 and a positive worker count.")
    batch(list(dict.fromkeys(ids)), args.workers, args.fresh)
