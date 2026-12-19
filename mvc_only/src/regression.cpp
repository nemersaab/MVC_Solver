#include "multi_clique.h"
#include "Sequential.h"
#include "SequentialParameterized.h"
#include "small_kernel.h"
#include "partition_bound.h"
#include "clique_path.h"
#include "triangle_cover.h"
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <random>
#include <vector>

using Row = unsigned long long;
using Rows = std::vector<Row>;

static CSRGraph makeGraph(const Rows& rows) {
    unsigned ends = 0;
    for (Row row : rows) ends += __builtin_popcountll(row);
    CSRGraph graph;
    graph.create(rows.size(), ends / 2);
    unsigned pos = 0;
    for (unsigned v = 0; v < rows.size(); ++v) {
        graph.srcPtr[v] = pos;
        for (Row row = rows[v]; row; row &= row - 1) {
            graph.dst[pos++] = __builtin_ctzll(row);
            ++graph.degree[v];
        }
    }
    graph.srcPtr[rows.size()] = pos;
    return graph;
}

// Pick the first uncovered edge and try each endpoint. This oracle has no
// reductions, degree ordering, or bound in common with the production search.
static unsigned exhaustive(const Rows& rows, Row remaining) {
    for (Row todo = remaining; todo; todo &= todo - 1) {
        unsigned v = __builtin_ctzll(todo);
        Row neighbors = rows[v] & remaining;
        if (neighbors) {
            Row u = neighbors & -neighbors;
            return 1 + std::min(exhaustive(rows, remaining ^ (1ULL << v)),
                                exhaustive(rows, remaining ^ u));
        }
    }
    return 0;
}

static void check(const Rows& rows) {
    unsigned optimum = exhaustive(rows, (1ULL << rows.size()) - 1);
    unsigned size = Sequential(makeGraph(rows), rows.size());
    CSRGraph denseInput = makeGraph(rows);
    CSRGraph reduced;
    unsigned offset = clique_path::reduce(denseInput, reduced);
    if (offset && offset + Sequential(reduced, reduced.vertexNum) != optimum) {
        std::cerr << "Clique-path offset disagrees with exhaustive optimum\n";
        std::exit(1);
    }
    unsigned denseSize = 0;
    unsigned long long nodes = 0;
    bool usedBitsets = small_kernel::solve(denseInput, denseSize, nodes);
    unsigned partitionSize = 0;
    if (partition_bound::solvePartition(denseInput, partitionSize) && partitionSize != optimum) {
        std::cerr << "Partition certificate disagrees with exhaustive optimum\n";
        std::exit(1);
    }
    denseInput.del();
    if (usedBitsets && denseSize != optimum) {
        std::cerr << "Bitset MVC search returned " << denseSize << ", expected " << optimum << '\n';
        std::exit(1);
    }
    unsigned yes = 0, no = 0;
    SequentialParameterized(makeGraph(rows), optimum, &yes);
    if (optimum) SequentialParameterized(makeGraph(rows), optimum - 1, &no);
    if (size != optimum || !yes || no) {
        std::cerr << "Expected cover size " << optimum << ", got " << size
                  << " (decision at and below optimum: " << yes << ", " << no << ")\n";
        for (Row row : rows) std::cerr << row << ' ';
        std::cerr << '\n';
        std::exit(1);
    }
}

static void addEdge(Rows& graph, unsigned u, unsigned v) {
    graph[u] |= 1ULL << v;
    graph[v] |= 1ULL << u;
}

// Independently enumerate all covers of the matching. With these endpoints
// fixed, every opposite clique can omit at most one of its vertices.
static unsigned enumerateMatching(const std::vector<std::vector<unsigned>>& cliques,
                                  unsigned pairs) {
    unsigned best = pairs;
    std::vector<unsigned> adjacent;
    for (const auto& clique : cliques) {
        unsigned mask = 0;
        for (unsigned endpoint : clique) mask |= 1u << endpoint;
        adjacent.push_back(mask);
    }
    unsigned even = ((1u << (2 * pairs)) - 1) / 3;
    for (unsigned chosen = 0; chosen < (1u << (2 * pairs)); ++chosen) {
        if (((chosen | (chosen >> 1)) & even) != even) continue;
        unsigned cost = __builtin_popcount(chosen) - pairs;
        for (unsigned mask : adjacent) cost += (mask & chosen) == 0;
        best = std::min(best, cost);
    }
    return best;
}

static void checkMatchingBlocks() {
    std::mt19937 rng(44373);
    for (unsigned trial = 0; trial < 80; ++trial) {
        std::vector<std::vector<unsigned>> cliques;
        for (unsigned v = 0; v < 8; ++v) {
            cliques.push_back({v});
            if (rng() % 3 == 0) cliques.push_back({v});
        }
        cliques.push_back({0, 2});
        cliques.push_back({4, 6});
        unsigned pairs = 4;
        for (unsigned t = 0; t < 1 + trial % 2; ++t) {
            std::vector<unsigned> terminal;
            for (unsigned block = 0; block < 2; ++block) {
                unsigned near = 2 * pairs++ + unsigned(rng() % 2);
                terminal.push_back(near);
                unsigned endpoint = 4 * block + rng() % 4;
                cliques.push_back({near ^ 1u, endpoint});
                if (rng() % 2) cliques.push_back({near ^ 1u, endpoint ^ 2u});
            }
            cliques.push_back(terminal);
        }
        unsigned cost;
        unsigned long long nodes = 0;
        if (!matching_blocks::solve(pairs, cliques, cost, nodes) ||
            cost != enumerateMatching(cliques, pairs)) {
            std::cerr << "Matching block reduction failed on trial " << trial << '\n';
            std::exit(1);
        }
    }
}

static void checkEndpointCovers() {
    std::mt19937 rng(9267);
    unsigned positive = 0;
    for (unsigned trial = 0; trial < 240; ++trial) {
        const unsigned pairs = trial == 0 ? 3 : 3 + rng()%5;
        std::vector<std::vector<unsigned>> groups{{0,2,4},{1,2,4}};
        for (unsigned i = 0; i < 3 + trial%40; ++i) {
            std::vector<unsigned> row;
            for (unsigned p = 0; p < pairs; ++p)
                if (rng()%3 == 0) row.push_back(2*p + unsigned(rng()%2));
            if (row.empty()) row.push_back(rng()%(2*pairs));
            groups.push_back(std::move(row));
        }
        // A cover of this instance must pay above the partition bound.
        if (trial == 0) groups = {{0,3},{1,2},{2,5},{3,4},{0,4},{1,5}};
        unsigned expected = enumerateMatching(groups,pairs);
        positive += expected != 0;
        unsigned long long nodes = 0;
        local_cover::Search local(pairs,groups);
        if (local.run(nodes) != (expected==0)) {
            std::cerr << "Local cover bound mismatch at trial " << trial << '\n';
            std::exit(1);
        }
        // Undo matching reductions and validate every original attachment.
        unsigned left=pairs;
        auto reduced=groups;
        partition_bound::MatchingHistory history;
        unsigned offset=partition_bound::reduceMatching(left,reduced,&history);
        local_cover::Search smaller(left,reduced);
        if (!offset && (!left || smaller.run(nodes))) {
            auto selected=history.lift(smaller.cover(),2*pairs);
            for (unsigned i=0;i<2*pairs;i+=2)
                if (selected[i]+selected[i+1]!=1) std::exit(1);
            for (const auto& clique:groups)
                if (!std::any_of(clique.begin(),clique.end(),[&](unsigned v){return selected[v];})) {
                    std::cerr << "Failed to lift matching cover on trial " << trial << '\n';
                    std::exit(1);
                }
        }
        partition_bound::PairCliqueSearch search(pairs,groups,pairs);
        unsigned result = search.solve(nodes);
        if (result != expected) {
            std::cerr << "Endpoint cover mismatch on trial " << trial << ": " << result << " vs " << expected << '\n';
            std::exit(1);
        }
    }
    if (!positive || positive == 240) {
        std::cerr << "Expected both tight and non-tight matching bounds\n";
        std::exit(1);
    }
}

static void checkTriangleCovers() {
    std::vector<unsigned> labels(30);
    std::iota(labels.begin(), labels.end(), 0);
    std::mt19937 rng(219);
    for (unsigned trial = 0; trial < 20; ++trial) {
        std::shuffle(labels.begin(), labels.end(), rng);
        Rows rows(labels.size());
        for (unsigned p = 0; p < 3; ++p) addEdge(rows,labels[2*p],labels[2*p+1]);
        for (unsigned t = 0; t < 8; ++t) {
            const unsigned pattern = trial % 2 ? t : t % 7;
            for (unsigned j = 0; j < 3; ++j) {
                unsigned v = labels[6+3*t+j];
                addEdge(rows,v,labels[6+3*t+(j+1)%3]);
                addEdge(rows,v,labels[2*j+((pattern>>j)&1)]);
            }
        }
        // Each triangle rules out one of the eight minimum-size endpoint
        // choices. Seven distinct patterns leave one feasible choice.
        CSRGraph graph = makeGraph(rows);
        unsigned size = 0;
        bool tight = triangle_cover::solve(graph,size);
        graph.del();
        if (tight != (trial % 2 == 0) || (tight && size != 19)) {
            std::cerr << "Incorrect triangle cover certificate on trial " << trial << '\n';
            std::exit(1);
        }
    }
}

static void checkMultipleCliques() {
    // Randomly labelled cycles, prisms and complete bipartite graphs.
    // Start with no incumbent to exercise both binary branches and pruning.
    std::mt19937 rng(1143);
    unsigned tested=0;
    for (unsigned trial=0;trial<90;trial++) {
        unsigned m=4+trial%5;
        Rows rows(2*m);
        std::vector<unsigned> p(2*m);
        std::iota(p.begin(),p.end(),0);
        std::shuffle(p.begin(),p.end(),rng);
        if (trial%3==0) {
            for (unsigned i=0;i<2*m;i++)
                addEdge(rows,p[i],p[(i+1)%(2*m)]);
        } else if (trial%3==1) {
            for (unsigned i=0;i<m;i++){
                addEdge(rows,p[i],p[(i+1)%m]);
                addEdge(rows,p[m+i],p[m+(i+1)%m]);
                addEdge(rows,p[i],p[m+i]);
            }
        } else {
            for (unsigned i=0;i<m;i++)
                for (unsigned j=0;j<4;j++) addEdge(rows,p[i],p[m+(i+j)%m]);
        }
        auto g=makeGraph(rows);
        multi_clique::Search test;
        if(!test.prepare(g))std::exit(1);
        test.visit(0);
        const unsigned opt=exhaustive(rows,(1ULL<<rows.size())-1);
        if(rows.size()-test.best!=opt || test.nodes>=test.limit)std::exit(1);
        std::vector<char> omitted(rows.size());
        for(int v:test.witness)omitted[v]=1;
        if(!checkedCover(g,omitted,opt))std::exit(1);
        g.del();
        ++tested;
    }
    std::cout << tested << " multiple-clique cases passed\n";
}

int main() {
    checkMultipleCliques();
    checkMatchingBlocks();
    checkTriangleCovers();
    checkEndpointCovers();
    // Compare the matching/clique tree to an independent edge-cover oracle.
    // Include cliques sharing an endpoint, and cliques touching both mates.
    std::mt19937 pairRandom(6763);
    for (unsigned trial = 0; trial < 400; ++trial) {
        unsigned pairs = 1 + pairRandom()%5, count = 1 + pairRandom()%6;
        Rows graph(2*pairs);
        for (unsigned i = 0; i < pairs; ++i) addEdge(graph, 2*i, 2*i+1);
        std::vector<std::vector<unsigned>> attachments(count);
        for (auto& neighbors : attachments) {
            unsigned start = graph.size(), width = 1 + pairRandom()%3;
            graph.resize(start + width);
            for (unsigned v = start; v < graph.size(); ++v) {
                unsigned endpoint = pairRandom()%(2*pairs);
                neighbors.push_back(endpoint);
                addEdge(graph, v, endpoint);
                for (unsigned u = start; u < v; ++u) addEdge(graph, u, v);
            }
        }
        unsigned optimum = exhaustive(graph, (1ULL<<graph.size())-1);
        unsigned baseline = graph.size() - pairs - count;
        unsigned long long visited = 0;
        partition_bound::PairCliqueSearch search(pairs, attachments, pairs);
        if (baseline + search.solve(visited) != optimum || !visited) {
            std::cerr << "Pair/clique MVC search disagrees with exhaustive optimum\n";
            return 1;
        }
        unsigned remaining = pairs;
        unsigned fixed = partition_bound::reduceMatching(remaining, attachments);
        unsigned upper = partition_bound::improveMatchingCover(remaining, attachments, remaining,
            std::chrono::steady_clock::now() + std::chrono::milliseconds(1));
        partition_bound::PairCliqueSearch kernel(remaining, attachments, upper);
        if (baseline + fixed + upper < optimum ||
            baseline + fixed + kernel.solve(visited) != optimum) {
            std::cerr << "Matching reduction disagrees with exhaustive optimum\n";
            return 1;
        }
    }
    // A matching of eight pairs and four disjoint triangles. Each triangle
    // vertex has one edge to a pair; omitting one vertex per group costs 16.
    Rows pairedGraph(28);
    std::vector<std::vector<unsigned>> groups;
    for (unsigned i = 0; i < 16; i += 2) {
        groups.push_back({i, i+1});
        addEdge(pairedGraph, i, i+1);
    }
    for (unsigned i = 16; i < 28; i += 3) {
        groups.push_back({i, i+1, i+2});
        for (unsigned j = 0; j < 3; ++j) {
            addEdge(pairedGraph, i+j, i+(j+1)%3);
            addEdge(pairedGraph, i+j, (i-16+j)%8);
        }
    }
    std::vector<unsigned> owner(28);
    for (unsigned i = 0; i < groups.size(); ++i)
        for (unsigned v : groups[i]) owner[v] = i;
    CSRGraph pairInput = makeGraph(pairedGraph);
    bool pairCertificate = partition_bound::repairPairCover(pairInput, groups, owner);
    pairInput.del();
    if (!pairCertificate || exhaustive(pairedGraph, (1ULL<<28)-1) != 16) return 1;
    // Twelve disjoint triangles force at least 24 vertices. Taking vertices
    // 3i and 3i+1 in each triangle also covers every connecting edge.
    Rows linkedTriangles(36);
    for (unsigned i = 0; i < 12; ++i) {
        unsigned v = 3*i;
        addEdge(linkedTriangles, v, v+1);
        addEdge(linkedTriangles, v+1, v+2);
        addEdge(linkedTriangles, v+2, v);
        addEdge(linkedTriangles, v, (v+3) % 36);
    }
    CSRGraph certificateInput = makeGraph(linkedTriangles);
    unsigned certifiedSize = 0;
    bool certified = partition_bound::solvePartition(certificateInput, certifiedSize);
    certificateInput.del();
    if (!certified || certifiedSize != 24) {
        std::cerr << "Expected a tight clique partition bound of 24\n";
        return 1;
    }
    unsigned cases = 0;
    for (unsigned n = 0; n <= 6; ++n) {
        unsigned edges = n ? n * (n - 1) / 2 : 0;
        for (unsigned mask = 0; mask < (1U << edges); ++mask) {
            Rows graph(n);
            unsigned bit = 0;
            for (unsigned u = 0; u < n; ++u)
                for (unsigned v = u + 1; v < n; ++v, ++bit)
                    if (mask & (1U << bit)) addEdge(graph, u, v);
            check(graph);
            ++cases;
        }
    }

    // Sparse connected residual graphs exercise folding and sparse branching.
    std::mt19937 random(343534);
    for (unsigned i = 0; i < 360; ++i) {
        unsigned n = 23 + i % 9;
        Rows graph(n);
        for (unsigned u = 0; u < n; ++u)
            for (unsigned v = u + 1; v < n; ++v)
                if (random() % 1000 < 60 + i % 70) addEdge(graph, u, v);
        check(graph);
        ++cases;
    }
    for (unsigned i = 0; i < 240; ++i) {
        unsigned n = 18 + i % 8;
        Rows graph(n);
        unsigned probability = 100 + i % 8 * 100;
        for (unsigned u = 0; u < n; ++u)
            for (unsigned v = u + 1; v < n; ++v)
                if (random() % 1000 < probability) addEdge(graph,u,v);
        check(graph);
        ++cases;
    }
    std::cout << cases << " graphs passed in optimization and decision modes; "
              << "400 matching/clique kernels, 80 matching block cases, 20 triangle cover cases and 240 endpoint cover cases passed\n";
}
