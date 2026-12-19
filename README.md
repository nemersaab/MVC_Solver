# MVC Solver

An exact C++17 solver for **Minimum Vertex Cover (MVC)**. Given an undirected graph, it computes the smallest number of vertices needed to cover every edge. It uses vertex-cover include/exclude branching, kernelization rules, and lower and upper bounds.

## Build and run

From the repository root, use Python 3.11 or newer and a C++17-capable compiler such as `g++`. The build script accepts a compiler path through the `CXX` environment variable.

```sh
python build_pace.py
python mvc_only/run_pace.py 6 --workers 1 --timeout 1800 --output mvc_only/pace_006.csv
```

The runner solves `vc-exact_006.gr`, compares the result and input hash with `pace_results.csv`, and writes the outcome to a CSV. Use `python3` if that is how Python is installed. For the whole benchmark, omit the instance ID.

```sh
python mvc_only/run_pace.py --workers 1 --timeout 1800 --output mvc_only/pace_full.csv
```

The timeout is measured in wall-clock seconds per instance. Increase `--workers` to run different instances concurrently. See the [solver documentation](mvc_only/README.md) for the algorithms, standalone executable, and additional reproduction commands.

## PACE 2019 dataset

The [dataset directory](dataset/pace2019_track1_vc_exact_all/) contains all 200 instances from the PACE 2019 exact vertex-cover track, from `vc-exact_001.gr` through `vc-exact_200.gr`. The odd-numbered instances were public during the competition. The even-numbered instances were released afterward.

Each `.gr` file uses the [PACE graph format](https://pacechallenge.org/2019/vc/vc_format/). The `p td n m` header gives the vertex and edge counts. Each edge record gives two vertex IDs, numbered from 1 through `n`.

| File | Contents |
| --- | --- |
| [`pace_results.csv`](pace_results.csv) | Reference optimum sizes and input SHA-256 checksums |
| [`mvc_only/mvc_recheck_200.csv`](mvc_only/mvc_recheck_200.csv) | Recorded solver outcomes, timings, and search node counts |

M. Ayaz Dzulfikar, Johannes K. Fichte, and Markus Hecher (2019). *PACE2019: Track 1 - Vertex Cover Instances*, version 2. Zenodo. [doi:10.5281/zenodo.3368306](https://doi.org/10.5281/zenodo.3368306). The graph files are redistributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
