"""Independently verify four exact PACE covers. No solver or reference CSV needed."""
import argparse
import gzip
from itertools import combinations
from pathlib import Path
from struct import Struct

ROOT = Path(__file__).resolve().parent
DATA = ROOT.parent / "dataset/pace2019_track1_vc_exact_all"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read_and_check(graph, solution):
    with graph.open() as source, solution.open() as witness:
        p, kind, n, m = source.readline().split()
        n, m = int(n), int(m)
        require((p, kind) == ("p", "td"), "Expected PACE graph")
        s, vc, size, k = witness.readline().split()
        k = int(k)
        require((s, vc, int(size)) == ("s", "vc", n), "Invalid witness header")
        ids = [int(x) for x in witness.read().split()]
        cover = set(ids)
        require(len(cover) == len(ids) == k and all(1 <= v <= n for v in ids),
                "Invalid vertex list or cover count")
        adj = [set() for _ in range(n+1)]
        edges = 0
        for line in source:
            u, v = map(int, line.split())
            require(1 <= u <= n and 1 <= v <= n and u != v, "Invalid edge")
            require(u in cover or v in cover, f"Uncovered edge {u} {v}")
            adj[u].add(v)
            adj[v].add(u)
            edges += 1
        require(edges == m, "Incorrect number of edges")
    return adj, k, m


def partition_bound(adj, k):
    # Greedily pack triangles, then edges. Each vertex is charged at most once.
    free = set(range(1, len(adj)))
    triangles = pairs = 0
    for v in range(1, len(adj)):
        if v not in free:
            continue
        for u in sorted(adj[v] & free):
            common = adj[v] & adj[u] & free
            if common:
                free.difference_update((v, u, min(common)))
                triangles += 1
                break
    for v in range(1, len(adj)):
        if v in free and (choices := adj[v] & free):
            free.difference_update((v, min(choices)))
            pairs += 1
    require(2*triangles + pairs == k, "Disjoint cliques did not prove optimality")
    return f"{triangles:,} disjoint triangles and {pairs:,} disjoint edges"


def replay(adj, k, filename):
    # Proof records contain little-endian unsigned 16-bit integers.
    # A pivot ID opens two child subtrees. Zero introduces a leaf whose
    # clique multiplicities upper-bound how many more vertices can be omitted.
    n = len(adj)-1
    one = Struct("<H")
    with gzip.open(filename, "rb") as proof:
        def number():
            return one.unpack(proof.read(2))[0]
        require(number() == n, "Proof for different graph size")
        total = number()
        require(0 < total <= 1024, "Invalid clique count")
        membership = [[] for _ in adj]
        for j in range(total):
            clique = [number() for _ in range(number())]
            require(clique and all(1 <= v <= n for v in clique), "Invalid clique")
            require(all(v in adj[u] for u,v in combinations(clique,2)), "Non-clique in proof")
            for v in clique:
                membership[v].append(j)
        weights = Struct(f"<{total}H")
        branches = leaves = 0

        def check(live, need):
            nonlocal branches, leaves
            require(need > 0, "A smaller cover exists in this branch")
            pivot = number()
            if pivot:
                require(pivot in live, "Invalid pivot")
                branches += 1
                rest = live - {pivot}
                check(rest - adj[pivot], need-1)  # exclude pivot, include neighbors
                check(rest, need)                 # include pivot
                return
            leaves += 1
            demand = number()
            require(demand > 0, "Zero demand")
            mult = weights.unpack(proof.read(weights.size))
            cost = sum(mult)
            for v in live:
                gap = demand
                for j in membership[v]:
                    gap -= mult[j]
                cost += max(0, gap)  # singleton copies
            require(cost < need*demand, "Insufficient bound at proof leaf")

        check(set(range(1,n+1)), n-k+1)
        require(not proof.read(1), "Trailing proof data")
    return f"{total:,} cliques, {branches:,} binary branches, {leaves:,} checked leaves"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--witnesses", type=Path, default=ROOT/"witnesses")
    args = parser.parse_args()
    for number in (16,161,183,40):
        graph = f"vc-exact_{number:03}"
        adj, k, edges = read_and_check(args.data/(graph+".gr"), args.witnesses/(graph+".sol"))
        if number in (16,40):
            reason = replay(adj, k, args.witnesses/(graph+".proof.gz"))
        else:
            reason = partition_bound(adj, k)
        print(f"{graph}  optimum {k:,}  |  {edges:,} edges checked  |  {reason}", flush=True)


if __name__ == "__main__":
    main()
