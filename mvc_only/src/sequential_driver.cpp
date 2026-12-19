#include "multi_clique.h"
#include "small_kernel.h"
#include "partition_bound.h"
#include "clique_path.h"
#include "triangle_cover.h"
#include "Sequential.h"
#include "SequentialParameterized.h"
#include "auxFunctions.h"
#include "helperFunctions.h"
#include <chrono>
#include <numeric>

int runSequential(Config config, CSRGraph graph) {
    using Clock = std::chrono::steady_clock;
    auto start = Clock::now();
    unsigned n = graph.vertexNum, m = graph.edgeNum, forced = 0;
    unsigned proved = 0;
    unsigned long long rootNodes = 0;
    partition_bound::MatchingKernel originalKernel, reducedKernel;
    bool closed = triangle_cover::solve(graph, proved);
    if (!closed && config.instance == MVC)
        closed = multi_clique::solve(graph,proved,rootNodes);
    if (!closed && config.instance == MVC)
        closed = partition_bound::solvePartition(graph, proved, &originalKernel, &rootNodes);
    if (!closed && n >= 30 && m <= 4ULL*n &&
            std::count(graph.degree, graph.degree + n, 2) >= n / 20) {
        CSRGraph reduced;
        forced = clique_path::reduce(graph, reduced);
        if (forced) {
            graph.del();
            graph = reduced;
            closed = partition_bound::solvePartition(graph, proved, &reducedKernel);
        }
    }
    if (!closed && reducedKernel.solve(proved, rootNodes)) {
        closed = true;
    } else if (!closed && originalKernel.solve(proved, rootNodes)) {
        forced = 0; // This kernel includes the full input's reduction offset.
        closed = true;
    }
    if (!closed && config.instance == MVC)
        closed = small_kernel::solve(graph, proved, rootNodes);
    if (closed) {
        proved += forced;
        if (config.instance == PVC)
            printf("Minimum is %s K: %u\n", proved <= config.k ? "less than or equal to" : "greater than", config.k);
        else
            printf("Size of minimum vertex cover: %u\n", proved);
        fprintf(stderr, "MVC_TREE nodes=%llu\n", rootNodes);
        graph.del();
        return 0;
    }
    if (config.reduceInduce && graph.vertexNum) {
        std::vector<int> degrees(graph.degree, graph.degree + graph.vertexNum);
        for (unsigned v = 0; v < graph.vertexNum; ++v)
            if (degrees[v] && std::binary_search(graph.dst + graph.srcPtr[v],
                    graph.dst + graph.srcPtr[v+1], v))
                deleteVertex(graph, v, degrees.data(), &forced);
        leafReductionRule(graph, degrees.data(), &forced, 0, graph.vertexNum-1);
        unsigned maxDegree = 0;
        graph = shrinkCSRGraph(graph, degrees.data(), &maxDegree);
    }
    // Everything outside a greedy independent set is a feasible cover.
    auto boundStart = Clock::now();
    std::vector<unsigned> order(graph.vertexNum);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](unsigned a, unsigned b) {
        return graph.degree[a] < graph.degree[b];
    });
    std::vector<bool> blocked(graph.vertexNum);
    unsigned upper = graph.vertexNum;
    for (unsigned v : order) {
        if (blocked[v]) continue;
        if (graph.degree[v] && std::binary_search(graph.dst + graph.srcPtr[v],
                graph.dst + graph.srcPtr[v+1], v)) continue;
        --upper;
        for (unsigned e = graph.srcPtr[v]; e < graph.srcPtr[v+1]; ++e)
            blocked[graph.dst[e]] = true;
    }
    unsigned initialUpper = upper + forced;
    auto boundEnd = Clock::now();
    unsigned result = 0, found = 0;
    if (config.instance == PVC) {
        if (config.k < forced || config.k >= initialUpper) {
            found = config.k >= initialUpper;
            graph.del();
        } else {
            SequentialParameterized(graph, config.k - forced, &found);
        }
        printf("Minimum is %s K: %u\n", found ? "less than or equal to" : "greater than", config.k);
    } else {
        result = forced + Sequential(graph, upper);
        printf("Size of minimum vertex cover: %u\n", result);
    }
    double elapsed = std::chrono::duration<double>(Clock::now() - start).count();
    double boundSeconds = std::chrono::duration<double>(boundEnd - boundStart).count();
    printResults(config, initialUpper, 0, boundSeconds, 0, result, elapsed, n, m, found);
    printf("Elapsed time: %fs\n", elapsed);
    return 0;
}

#ifdef SEQUENTIAL_MAIN
int main(int argc, char** argv) {
    Config config = parseArgs(argc, argv);
    config.version = SEQUENTIAL;
    return runSequential(config, createCSRGraphFromFile(config.graphFileName));
}
#endif


