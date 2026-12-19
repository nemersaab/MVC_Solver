"""Recreate the portable integer certificates for both small graphs."""
from pathlib import Path
import argparse, gzip, os, shutil, subprocess, tempfile
root = Path(__file__).resolve().parent
data = root.parent / "dataset/pace2019_track1_vc_exact_all"
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--witnesses", type=Path, default=root/"replay",
                    help="Directory containing new .sol files without proofs")
witnesses = parser.parse_args().witnesses.resolve()
with tempfile.TemporaryDirectory() as tmp:
    binary = Path(tmp) / ("export.exe" if os.name == "nt" else "export")
    subprocess.run([os.getenv("CXX","g++"), "-std=c++17", "-O3",
                    *(["-static"] if os.name=="nt" else []),
                    root / "export_proof.cpp", root / "src/CSRGraphRep.cpp",
                    "-o", binary], check=True)
    for graph in ("vc-exact_016", "vc-exact_040"):
        raw = Path(tmp) / "tree"
        dest = witnesses / (graph+".proof.gz")
        subprocess.run([binary, data / (graph+".gr"), witnesses / (graph+".sol"), raw], check=True)
        with raw.open("rb") as src, gzip.open(dest, "xb", compresslevel=3) as out:
            shutil.copyfileobj(src, out)
        print(graph, dest.stat().st_size, "compressed bytes", flush=True)
