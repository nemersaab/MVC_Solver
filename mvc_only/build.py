"""Build the standalone C++17 MVC solver or its exhaustive regression test."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--test", action="store_true", help="build and run the regression suite")
    args = parser.parse_args()
    root = Path(__file__).resolve().parent
    compiler = os.environ.get("CXX") or shutil.which("g++")
    if not compiler and Path("C:/msys64/ucrt64/bin/g++.exe").is_file():
        compiler = "C:/msys64/ucrt64/bin/g++.exe"
    if not compiler:
        parser.error("Set CXX to a C++17 compiler or add g++ to PATH.")
    compiler = shutil.which(compiler) or compiler
    env = dict(os.environ, PATH=str(Path(compiler).parent) + os.pathsep + os.environ["PATH"])
    flags = ["-std=c++17", "-O3"]
    if os.name == "nt":
        flags += ["-static", "-Wl,--stack,33554432"]
    sources = ["Sequential", "SequentialParameterized", "CSRGraphRep", "helperFunctions"]
    if args.test:
        sources += ["regression"]
        name = "mvc_regression"
    else:
        sources += ["sequential_driver", "auxFunctions", "crown", "hopcroft_karp"]
        flags += ["-DSEQUENTIAL_MAIN"]
        name = os.environ.get("MVC_BUILD_NAME", "mvc_only")
    output_dir = root if args.test or os.environ.get("MVC_BUILD_NAME") else root / "bin"
    output_dir.mkdir(exist_ok=True)
    binary = output_dir / (name + (".exe" if os.name == "nt" else ""))
    files = [root / "src" / (source + ".cpp") for source in sources]
    subprocess.run([compiler, *flags, *files, "-o", binary], check=True, env=env)
    if args.test:
        subprocess.run([binary], check=True, env=env)


if __name__ == "__main__":
    main()
