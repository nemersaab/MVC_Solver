# MVC-only exact vertex cover solver

The executable reads a graph and returns its minimum vertex cover size. It also supports deciding whether a cover of size at most `k` exists. The C++ solver runs independently of Python, the PACE dataset and the reference results.

## Allowed methods

Use MVC include/exclude branching, graph reductions and lower or upper bounds. Keep SAT and MaxSAT, simplex and other LP solvers, integer programming and general constraint solvers out of both preprocessing and search. A heuristic can improve an upper bound by constructing a feasible vertex cover. Only a valid bound or an exact reduction can justify pruning.

The function named `lpReductionRule` implements the Nemhauser–Trotter reduction by matching on two copies of the graph. Its helper `updateLP` finds augmenting paths. The same matching construction supports the cycle bound. At a reduction fixed point a perfect matching on the doubled graph gives the lower bound `ceil(n/2)` on the remaining active vertices. The general search builds cliques greedily with two units of demand per vertex. The multiple-clique search uses the larger integer multiplicities described below. All these steps use graph operations and integer counts.

## Four previously timed-out graphs

The files in `mvc_only/witnesses` contain the actual covers. Run `python mvc_only/verify_four.py` from the project root to check feasibility and optimality with Python alone. The checker reads the original input edges, the four solution files and the two compressed proofs. It requires neither the C++ solver nor the reference results.

| Graph | Optimum | Solver seconds | Reported nodes | Lower bound certificate |
| --- | ---: | ---: | ---: | --- |
| 016 | 128 | 0.058 | 0 | 50 cliques covering every vertex twice |
| 040 | 145 | 26.819 | 152,909 | 76,454 binary branches and 76,455 integer clique bounds |
| 161 | 86,645 | 5.305 | 4,951 | 35,149 triangles and 16,347 edges, all vertex-disjoint |
| 183 | 45,338 | 6.526 | 83,672 | 18,256 triangles and 8,826 edges, all vertex-disjoint |

Times are elapsed seconds from four concurrent CPU runs on the same computer, including graph loading and solution output. Exporting and replaying the proof files are separate operations. The four inputs previously exceeded 1,800 seconds each. Node counters depend on the search implementation. In particular a successful bound certificate can require substantial work even when it reports zero branch nodes.

### Overlapping clique bounds

A cover can omit at most one vertex from any clique. In 016 each of the 153 vertices belongs to two of the 50 cliques. Thus a cover omits at most 25 vertices, giving the lower bound 128. A cover of that size attains the bound.

In 040 a cover of 144 would omit at least 66 vertices. At each node choose a remaining vertex, exclude it and include its neighbors in the first child, then include it in the other child. A leaf gives a list of nonnegative integer clique multiplicities. If a live vertex belongs to fewer than D copies, add singleton copies to bring its coverage to D. For W total copies including these singletons, at most floor(W/D) live vertices can be omitted. The checker verifies the strict inequality W < D times the number of further omissions required at every leaf. Both children are checked at every branch. The 145-vertex cover and this lower bound establish optimality.

The multiplicities come from repeatedly adjusting clique copy counts using the coverage deficits of their vertices. That heuristic only proposes weights. The integer counting argument above justifies every prune. There is no optimization library or simplex procedure.

### Local matching reductions

For 161 and 183 the graph admits a partition into disjoint edges and triangles. A tight cover takes one endpoint per edge and two vertices per triangle. The solver reduces private edges and builds small local tables for neighborhoods with at most four matching edges. It prices all three covers of each edge, including taking both endpoints. Each adjacent clique that must be taken in full costs one extra vertex. If this local minimum exceeds zero the partition bound is unattainable in that branch. Vertices present in every cheapest local cover are forced at the tight bound. The solver never sums costs of overlapping neighborhoods. It can branch on either endpoint of an undecided edge. Taking both costs an extra vertex and cannot attain the partition bound.

When a tight cover is found, the solver undoes the edge reductions and checks every original edge. If the limited search fails it returns control to the remaining MVC routines. Failure to find a tight cover alone never certifies an optimum. The independent checker uses only the original graph and the proposed vertex list to verify these two results.

### Reproduce the four results

From the project root with Python 3.11 or newer and g++ available, run the following commands. The first command rebuilds the executable. Skip it to use the included Windows binary. The output folder must be new. The proof export uses a temporary C++ executable and writes a fresh proof alongside each of the two smaller covers.

```powershell
python build_pace.py
python mvc_only/run_four.py --output mvc_only/replay
python mvc_only/export_proofs.py --witnesses mvc_only/replay
python mvc_only/verify_four.py --witnesses mvc_only/replay
```

The two new optimization paths support one-based PACE solution export through the `MVC_WITNESS` environment variable. The ordinary runner reports sizes and node counts. Other search paths only guarantee the cover size.

## Running a graph

From the project directory on Windows, use the bundled executable.

```powershell
.\mvc_only\bin\mvc_only.exe -f .\dataset\pace2019_track1_vc_exact_all\vc-exact_006.gr
.\mvc_only\bin\mvc_only.exe -f .\dataset\pace2019_track1_vc_exact_all\vc-exact_006.gr -i pvc -k 100
```

To rebuild with a C++17-capable g++, run `python mvc_only/build.py`. Run `python mvc_only/build.py --test` to build and execute the independent regression suite. On Linux the binary is `./mvc_only/bin/mvc_only`. The reader accepts one-based PACE files and the original solver's zero-based edge-list format.

## What the solver searches

Each exact search chooses a vertex `v` in the current reduced graph. One child takes `v` into the cover. The other excludes `v` and takes every neighbor. The driver can try a bounded search for a tight cover before invoking the general search. The general implementation can also force mirror vertices in the first child. A vertex created by folding represents an equivalent reduced MVC subproblem.

| Stage | Use in this version |
| --- | --- |
| Multiple clique membership | For small graphs with maximum degree at most 12 and uniform membership in two to four selected cliques, use integer clique multiplicities and branch on graph vertices. |
| Local matching bounds | For suitable large matching kernels apply small local cover tables, then reconstruct and verify a tight cover on the original input. |
| Root preprocessing | A clique partition gives a lower bound of `n - number_of_cliques`. Local swaps try to omit one vertex per clique. When all original edges have a covered endpoint, this cover attains the lower bound and proves the optimum. A failed attempt falls through to MVC search. |
| Matching between clique groups | When one side is a matching and every opposite clique vertex has one external neighbor, the solver contracts private matching edges and improves a feasible cover by swapping endpoints. It can branch directly on a remaining matching endpoint when preprocessing leaves at most 600 pairs. Larger unresolved kernels fall back to general MVC search after the block reduction and upper bound attempts. |
| Triangles next to a matching | The solver identifies disjoint triangles whose vertices each have one neighbor on a matching edge. A spectral score and endpoint swaps propose a cover. The solver checks every input edge and accepts only a cover of size `pairs + 2 * triangles`, the clique lower bound. |
| Small blocks of matching edges | Some terminal cliques attach to the rest of the graph through private matching edges. When each terminal has at most one attachment option per block, the solver tabulates the cost and boundary effect of each local cover. It uses this reduction for at most 16 pairs per block and 64 terminals per connected region. |
| Paths joining two cliques | For a path `a-x-y-b` with both internal degrees equal to two, shorten the path to `a-b` and add one to the cover offset. If the two remaining neighborhoods are disjoint cliques and the shortcut edge is new, a funnel removes `a,b`, joins the neighborhoods and adds one more. The implementation then forces duplicate clique vertices with identical closed neighborhoods and folds further degree-two vertices. |
| Improving the cover | A tabu search swaps which vertex is omitted within a clique. On dense uniform partitions, persistent uncovered edges increase the penalties for moves between the same two cliques. The resulting candidate must cover every edge and match the clique lower bound. |
| General MVC search | Applies graph reductions including leaf, triangle, dominance, matching-based Nemhauser–Trotter, unconfined, folding, twin, funnel and desk rules. Feasible covers tighten the upper bound. Edge count, double-cover matching, clique, greedy weighted clique and cycle bounds can prune a node. |
| Small dense inputs | For at most 256 vertices and maximum degree above 12, optimization mode can use bitsets for the residual graph. This search applies low-degree reductions, a disjoint-clique bound and the same include/exclude decision. |

The optimization driver lives in `src/sequential_driver.cpp`. The binary branch sites are in `src/Sequential.cpp`, `src/small_kernel.h`, `src/pair_clique_search.h`, `src/local_cover.h`, `src/multi_clique.h` and `src/matching_blocks.h`. The executable reports the optimum cardinality.

For the small-block reduction, preprocessing enumerates the three covers of each matching edge by joining two half-block tables. A table entry records the selected endpoints, the local cost and the terminal cliques that can omit a vertex. A cheaper or equally costly entry that helps every terminal in another entry can replace that entry. The remaining search branches on including or excluding an actual matching endpoint. When no block lets a terminal omit a vertex, the cover takes its whole clique and pays one extra. The reported node count for this reduction counts binary search decisions. It excludes local table enumeration.

In the matching case, each pair needs one cover vertex and a clique of size `s` needs at least `s-1`. Once the pair endpoints have been chosen, a clique can omit a vertex if its external neighbor is covered. Otherwise the clique pays one extra vertex. Taking both ends of a matching edge also costs one extra. This gives an exact objective for every endpoint cover. The search tracks the extra cost directly on graph vertices. If just one undecided endpoint can still help a clique, taking that endpoint is safe: a cover omitting it pays for the entire clique, and one of those clique vertices can be exchanged for the endpoint.

For example, on `vc-exact_075` the clique-path preprocessing reduces 26,300 vertices to 500 and accumulates an offset of 15,900. The remaining 100 cliques of size five require at least 400 cover vertices. A checked cover attains 400, proving an optimum of 16,300 on the input.

## Reproducing PACE runs

Use `mvc_only/mvc_recheck_200.csv` for results from this build. The four formerly difficult cases ran together first. Then the runner reused these four rows after checking the executable hash, input hashes and optima, and processed the remaining graphs with five concurrent CPU workers. Each graph had a wall-clock limit of 1,800 seconds. The same executable produced every row. The graph IDs in the reproduction script select only which files to run. The C++ methods depend on graph structure and receive no known optimum.

From the project root, `python build_pace.py` builds the MVC-only executable.
`python solve_pace.py 6` runs it on instance 006 and saves the verified result
in `mvc_only/verified_results`. With no instance IDs the runner attempts all 200
graphs, with a 30-minute limit per graph. Repeated runs reuse results with
matching graph and executable hashes.

With Python 3.11 or newer, run the following from the project directory. Each invocation writes a new CSV. Choose a fresh output filename for another run.

The release archive includes the 200 PACE inputs, the reference CSV, and the validation results in `mvc_only/mvc_recheck_200.csv`. On Colab's CPU runtime, extract the archive and run `python build_pace.py` from its root before using the runner. A locally rebuilt executable produces its own benchmark records.

The validation CSV identifies the executable and graph by SHA-256. The `proof_method` field in the separate reference CSV describes the origin of the comparison values. The executable receives only the graph path. A zero node count is possible when preprocessing finds a feasible cover that matches a proven lower bound.

```powershell
python mvc_only/run_pace.py 6 44 45 50 51 62 67 70 --timeout 1800 --output mvc_only/selected.csv
python mvc_only/run_pace.py --workers 4 --timeout 1800 --output mvc_only/full_30min.csv
python mvc_only/run_pace.py --workers 4 --timeout 1800 --resume-from mvc_only/full_30min.csv --output mvc_only/continued.csv
```

The runner launches the executable with just the input path. It checks each completed optimum and input hash against `pace_results.csv`, records the executable hash, and leaves the optimum and node count blank on timeout. It flushes one row per completion. A resumed run reuses verified rows whose graph, executable, reference optimum and elapsed time match the new run's requirements. It retries unfinished graphs and prior timeouts. For a different folder layout, pass `--data` and `--reference`.
