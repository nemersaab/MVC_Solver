#include "Sequential.h"
#include "helperFunctions.h"
#include <algorithm>
#include <cstdint>
#include <chrono>
#include <numeric>
#include <cstdio>
#include <memory>
#include <utility>
#include <vector>
#include <set>
#include <queue>
#include <functional>

namespace {
std::uint64_t mvcNodes = 0;
using Vertices = std::vector<unsigned>;
bool adjacent(CSRGraph g, unsigned a, unsigned b) {
    return std::binary_search(g.dst + g.srcPtr[a], g.dst + g.srcPtr[a+1], b);
}

// The unused demand of a vertex is measured in half units. A clique
// contributes at most its weight to any independent set.
unsigned weightedCoverBound(CSRGraph g, const Vertices& active, const std::vector<int>& degree,
                            std::vector<Vertices>& partition) {
    std::vector<int> demand(g.vertexNum, 2);
    unsigned halfUnits = 0;
    for (unsigned v : active) {
        if (!demand[v]) continue;
        Vertices group{v};
        for (unsigned e = g.srcPtr[v]; e < g.srcPtr[v+1]; ++e) {
            unsigned u = g.dst[e];
            if (degree[u] <= 0 || !demand[u]) continue;
            if (std::all_of(group.begin(), group.end(), [&](unsigned w){return adjacent(g,u,w);}))
                group.push_back(u);
        }
        for (unsigned u : group) demand[u] = 0;
        partition.push_back(std::move(group));
    }
    unsigned best = active.size() - partition.size();
    if (active.size() > 1024) return best;
    for (unsigned v : active) demand[v] = 2;
    for (unsigned v : active) {
        while (demand[v]) {
            Vertices group{v}, candidates;
            for (unsigned e = g.srcPtr[v]; e < g.srcPtr[v+1]; ++e) {
                unsigned u = g.dst[e];
                if (degree[u] > 0 && demand[u]) candidates.push_back(u);
            }
            std::stable_sort(candidates.begin(), candidates.end(), [&](unsigned a,unsigned b){
                return demand[a] > demand[b];
            });
            for (unsigned u : candidates)
                if (std::all_of(group.begin(),group.end(),[&](unsigned w){return adjacent(g,u,w);}))
                    group.push_back(u);
            for (unsigned u : group) --demand[u];
            ++halfUnits;
        }
    }
    return std::max(best, unsigned(active.size()) - halfUnits/2);
}

// Change one representative at a time. Persistent conflicts guide moves.
 // Only a conflict-free assignment can improve the incumbent here.
bool repairRepresentatives(CSRGraph g, const std::vector<Vertices>& groups) {
    if (groups.size()<2 || groups.size()>256) return false;
    std::vector<unsigned> choice, penalties(groups.size(),1);
    for (const auto& group:groups) choice.push_back(group.front());
    for (unsigned pass=0; pass<5; ++pass) {
        bool clean=true;
        for (unsigned j=0; j<groups.size(); ++j) {
            auto conflicts = [&](unsigned v) {
                unsigned score=0;
                for (unsigned k=0; k<groups.size(); ++k)
                    if (k!=j && adjacent(g,v,choice[k])) score+=penalties[k];
                return score;
            };
            unsigned bestScore=conflicts(choice[j]);
            if (!bestScore) continue;
            clean=false;
            ++penalties[j];
            for (unsigned v:groups[j]) {
                unsigned score=conflicts(v);
                if (score<bestScore) { bestScore=score; choice[j]=v; }
                if (!bestScore) break;
            }
        }
        if (clean) return true;
    }
    return false;
}

// At a tight partition bound, improving the incumbent requires one omitted
// vertex per group. A vertex adjacent to an entire other group must be taken.
bool propagateGroups(CSRGraph g, const std::vector<Vertices>& groups,
                     std::vector<int>& degree, unsigned& cost) {
    std::vector<unsigned> owner(g.vertexNum), hits(groups.size());
    for (unsigned j=0; j<groups.size(); ++j)
        for (unsigned v : groups[j]) owner[v]=j;
    for (unsigned j=0; j<groups.size(); ++j) {
        for (unsigned v : groups[j]) {
            Vertices touched;
            for (unsigned e=g.srcPtr[v]; e<g.srcPtr[v+1]; ++e) {
                unsigned u=g.dst[e], k=owner[u];
                if (degree[u]<=0 || k==j) continue;
                if (!hits[k]) touched.push_back(k);
                if (++hits[k]==groups[k].size()) {
                    deleteVertex(g,v,degree.data(),&cost);
                    return true;
                }
            }
            for (unsigned k:touched) hits[k]=0;
        }
    }
    return false;
}

// When all groups use the same colors, verify an actual automorphism of
// the residual graph before fixing a representative in the first group.
bool reduceColorSymmetry(CSRGraph g, const std::vector<Vertices>& groups,
                         std::vector<int>& degree, unsigned& cost) {
    const unsigned width=groups.front().size();
    if (width<2 || width>32 || groups.size()>512) return false;
    for (const auto& group:groups) if (group.size()!=width) return false;
    Vertices image(g.vertexNum);
    std::iota(image.begin(),image.end(),0);
    for (unsigned c=1; c<width; ++c) {
        for (const auto& group:groups) std::swap(image[group[0]],image[group[c]]);
        bool symmetric=true;
        for (const auto& group:groups) {
            for (unsigned v : {group[0],group[c]}) {
                for (unsigned e=g.srcPtr[v]; e<g.srcPtr[v+1]; ++e) {
                    unsigned u=g.dst[e];
                    if (degree[u]>0 && !adjacent(g,image[v],image[u])) { symmetric=false; break; }
                }
                if (!symmetric) break;
            }
            if (!symmetric) break;
        }
        if (symmetric) {
            deleteVertex(g,groups.front()[c],degree.data(),&cost);
            return true;
        }
        for (const auto& group:groups) std::swap(image[group[0]],image[group[c]]);
    }
    return false;
}

// Apply local reductions through a work queue so a changed neighborhood is
// revisited without rescanning the whole graph after every fold or funnel.
class LocalReductions {
    std::vector<std::set<unsigned>> rows;
    using Pending = std::pair<unsigned, unsigned>;
    std::vector<int> queuedDegree;
    std::priority_queue<Pending, std::vector<Pending>, std::greater<Pending>> pending;
    unsigned offset = 0;

    void touch(unsigned v) {
        unsigned degree = rows[v].size();
        if (degree > 0 && degree <= 8 && queuedDegree[v] != int(degree)) {
            queuedDegree[v] = degree;
            pending.emplace(degree, v);
        }
    }

    void erase(unsigned v) {
        auto neighbors = rows[v];
        rows[v].clear();
        for (unsigned u : neighbors) {
            rows[u].erase(v);
            touch(u);
            // A degree or adjacency change can enable a neighbor's rule.
            for (unsigned w : rows[u]) touch(w);
        }
    }

    void connect(unsigned u, unsigned v) {
        if (u != v && rows[u].insert(v).second) {
            rows[v].insert(u);
            touch(u);
            touch(v);
            for (unsigned w : rows[u]) touch(w);
            for (unsigned w : rows[v]) touch(w);
        }
    }

    bool clique(const Vertices& vertices) const {
        for (unsigned i = 0; i < vertices.size(); ++i)
            for (unsigned j = i + 1; j < vertices.size(); ++j)
                if (!rows[vertices[i]].count(vertices[j])) return false;
        return true;
    }

    void fold(const Vertices& centers, const Vertices& neighbors) {
        std::set<unsigned> outside;
        for (unsigned u : neighbors)
            outside.insert(rows[u].begin(), rows[u].end());
        for (unsigned v : centers) outside.erase(v);
        for (unsigned u : neighbors) outside.erase(u);
        for (unsigned v : centers) erase(v);
        for (unsigned u : neighbors) erase(u);
        unsigned merged = neighbors.front();
        for (unsigned u : outside) connect(merged, u);
        offset += centers.size();
    }

    bool reduce(unsigned v) {
        Vertices neighbors(rows[v].begin(), rows[v].end());
        if (neighbors.empty()) return false;
        if (neighbors.size() == 1) {
            erase(neighbors[0]);
            ++offset;
            return true;
        }
        if (neighbors.size() == 2 && !rows[neighbors[0]].count(neighbors[1])) {
            fold({v}, neighbors);
            return true;
        }
        // Simplicial vertices can be excluded by choosing all their neighbors.
        if (neighbors.size() <= 8 && clique(neighbors)) {
            for (unsigned u : neighbors) erase(u);
            offset += neighbors.size();
            return true;
        }
        if (neighbors.size() == 3) {
            for (unsigned twin : rows[neighbors[0]]) {
                if (twin == v || rows[twin] != rows[v]) continue;
                bool independent = true;
                for (unsigned i = 0; i < 3; ++i)
                    for (unsigned j = i + 1; j < 3; ++j)
                        if (rows[neighbors[i]].count(neighbors[j])) independent = false;
                if (independent) {
                    fold({v, twin}, neighbors);
                } else {
                    for (unsigned u : neighbors) erase(u);
                    offset += 3;
                }
                return true;
            }
        }
        if (neighbors.size() <= 8) {
            for (unsigned u : neighbors) {
                Vertices rest;
                for (unsigned w : neighbors) if (w != u) rest.push_back(w);
                if (!clique(rest)) continue;
                // {v} and {u} are alternatives. Their common neighbors are
                // forced, and the two exclusive neighborhoods must be joined.
                Vertices common, left, right;
                for (unsigned w : rest)
                    (rows[u].count(w) ? common : left).push_back(w);
                for (unsigned w : rows[u])
                    if (w != v && !rows[v].count(w)) right.push_back(w);
                erase(v);
                erase(u);
                for (unsigned w : common) erase(w);
                for (unsigned a : left)
                    for (unsigned b : right) connect(a, b);
                offset += 1 + common.size();
                return true;
            }
        }
        // A chordless four-cycle with at most two external neighbors on
        // either side is a desk. Its opposite pairs are alternatives.
        if (neighbors.size() == 3 || neighbors.size() == 4) {
            for (unsigned i = 0; i < neighbors.size(); ++i) {
                unsigned a = neighbors[i];
                if (rows[a].size() < 3 || rows[a].size() > 4) continue;
                for (unsigned j = i + 1; j < neighbors.size(); ++j) {
                    unsigned b = neighbors[j];
                    if (rows[b].size() < 3 || rows[b].size() > 4 || rows[a].count(b)) continue;
                    for (unsigned w : rows[a]) {
                        if (w == v || rows[v].count(w) || !rows[b].count(w) ||
                            rows[w].size() < 3 || rows[w].size() > 4) continue;
                        std::set<unsigned> left = rows[v], right = rows[a];
                        left.insert(rows[w].begin(), rows[w].end());
                        right.insert(rows[b].begin(), rows[b].end());
                        left.erase(a); left.erase(b);
                        right.erase(v); right.erase(w);
                        if (left.size() > 2 || right.size() > 2) continue;
                        bool disjoint = true;
                        for (unsigned u : left) if (right.count(u)) disjoint = false;
                        if (!disjoint) continue;
                        erase(v); erase(w); erase(a); erase(b);
                        for (unsigned u : left)
                            for (unsigned t : right) connect(u, t);
                        offset += 2;
                        return true;
                    }
                }
            }
        }
        return false;
    }

public:
    unsigned apply(CSRGraph g, const Vertices& active, const std::vector<int>& degree,
                   CSRGraph& reduced) {
        rows.resize(g.vertexNum);
        queuedDegree.assign(g.vertexNum, -1);
        for (unsigned v : active) {
            for (unsigned e = g.srcPtr[v]; e < g.srcPtr[v+1]; ++e)
                if (degree[g.dst[e]] > 0) rows[v].insert(g.dst[e]);
            touch(v);
        }
        while (!pending.empty()) {
            auto entry = pending.top();
            pending.pop();
            unsigned v = entry.second;
            if (queuedDegree[v] != int(entry.first)) continue;
            queuedDegree[v] = -1;
            if (entry.first != rows[v].size()) { touch(v); continue; }
            reduce(v);
        }
        if (!offset) return 0;
        std::vector<unsigned> index(g.vertexNum);
        unsigned n = 0, ends = 0;
        for (unsigned v = 0; v < rows.size(); ++v)
            if (!rows[v].empty()) {
                index[v] = n++;
                ends += rows[v].size();
            }
        reduced.create(n, ends / 2);
        unsigned pos = 0;
        for (unsigned v = 0; v < rows.size(); ++v) {
            if (rows[v].empty()) continue;
            unsigned i = index[v];
            reduced.srcPtr[i] = pos;
            reduced.degree[i] = rows[v].size();
            for (unsigned u : rows[v]) reduced.dst[pos++] = index[u];
        }
        reduced.srcPtr[n] = pos;
        return offset;
    }
};

unsigned coverUpperBound(CSRGraph g, const Vertices& active, const std::vector<int>& degree) {
    using Entry = std::pair<int, unsigned>;
    std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> queue;
    std::vector<int> remaining(g.vertexNum, -1);
    for (unsigned v : active) remaining[v] = degree[v];
    for (unsigned v : active) queue.emplace(remaining[v], v);
    unsigned independent = 0;
    while (!queue.empty()) {
        auto entry = queue.top();
        queue.pop();
        unsigned v = entry.second;
        if (remaining[v] != entry.first) continue;
        ++independent;
        Vertices removed{v};
        for (unsigned e = g.srcPtr[v]; e < g.srcPtr[v+1]; ++e)
            if (remaining[g.dst[e]] >= 0) removed.push_back(g.dst[e]);
        for (unsigned u : removed) remaining[u] = -1;
        for (unsigned u : removed)
            for (unsigned e = g.srcPtr[u]; e < g.srcPtr[u+1]; ++e) {
                unsigned w = g.dst[e];
                if (remaining[w] >= 0) queue.emplace(--remaining[w], w);
            }
    }
    return active.size() - independent;
}

// Preprocessing only: improve a valid independent set with random restarts
// and one-for-one swaps. Its complement is always a valid cover upper bound.
unsigned preprocessingCover(CSRGraph g, const std::vector<int>& degree) {
    Vertices vertices;
    std::uint64_t ends = 0;
    for (unsigned v = 0; v < g.vertexNum; ++v)
        if (degree[v] > 0) { vertices.push_back(v); ends += degree[v]; }
    const unsigned n = vertices.size();
    if (!n) return 0;
    if (n > 30000 || ends > 4000000) return n;
    unsigned best = n;
    std::uint64_t state = 0x9e3779b97f4a7c15ULL ^ n ^ ends;
    auto random = [&]() {
        state ^= state << 13; state ^= state >> 7; state ^= state << 17;
        return state;
    };
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::milliseconds(1500);
    std::vector<unsigned char> in(g.vertexNum, 0);
    for (unsigned restart = 0; restart < 16; ++restart) {
        if (restart && std::chrono::steady_clock::now() >= deadline) break;
        std::fill(in.begin(), in.end(), 0);
        if (restart)
            for (unsigned i = n - 1; i > 0; --i)
                std::swap(vertices[i], vertices[random() % (i + 1)]);
        else
            std::sort(vertices.begin(), vertices.end(), [&](unsigned a, unsigned b) {
                return degree[a] < degree[b] || (degree[a] == degree[b] && a < b);
            });
        unsigned independent = 0;
        auto augment = [&]() {
            for (unsigned v : vertices) {
                if (in[v]) continue;
                bool free = true;
                for (unsigned e = g.srcPtr[v]; e < g.srcPtr[v+1]; ++e)
                    if (in[g.dst[e]]) { free = false; break; }
                if (free) { in[v] = 1; ++independent; }
            }
        };
        augment();
        best = std::min(best, n - independent);
        for (unsigned pass = 0; pass < 4; ++pass) {
            if (std::chrono::steady_clock::now() >= deadline) break;
            bool moved = false;
            for (unsigned v : vertices) {
                if (in[v]) continue;
                unsigned conflict = g.vertexNum;
                bool multiple = false;
                for (unsigned e = g.srcPtr[v]; e < g.srcPtr[v+1]; ++e)
                    if (in[g.dst[e]]) {
                        if (conflict != g.vertexNum) { multiple = true; break; }
                        conflict = g.dst[e];
                    }
                if (!multiple && conflict != g.vertexNum) {
                    in[conflict] = 0; in[v] = 1; moved = true;
                    augment();
                    best = std::min(best, n - independent);
                    break;
                }
            }
            if (!moved) break;
        }
    }
    return best;
}

// Fold disjoint degree-two paths. An optimum either selects both endpoints
// or selects the center. The merged endpoint represents the extra unit of cost.
unsigned foldPaths(CSRGraph g, const Vertices& active, const std::vector<int>& degree,
                   CSRGraph& folded) {
    std::vector<int> representative(g.vertexNum, -1);
    unsigned count = 0;
    for (unsigned v : active) {
        if (degree[v] != 2 || representative[v] != -1) continue;
        unsigned neighbor[2], k = 0;
        for (unsigned e = g.srcPtr[v]; e < g.srcPtr[v+1]; ++e)
            if (degree[g.dst[e]] > 0) neighbor[k++] = g.dst[e];
        unsigned a = neighbor[0], b = neighbor[1];
        if (representative[a] != -1 || representative[b] != -1 ||
            std::binary_search(g.dst + g.srcPtr[a], g.dst + g.srcPtr[a+1], b)) continue;
        representative[v] = -2;
        representative[a] = representative[b] = count++;
    }
    if (!count) return 0;
    unsigned n = count;
    for (unsigned v : active)
        if (representative[v] == -1) representative[v] = n++;
    std::vector<Vertices> rows(n);
    for (unsigned v : active) {
        int a = representative[v];
        if (a < 0) continue;
        for (unsigned e = g.srcPtr[v]; e < g.srcPtr[v+1]; ++e) {
            int b = representative[g.dst[e]];
            if (b >= 0 && a != b) rows[a].push_back(b);
        }
    }
    unsigned ends = 0;
    for (auto& row : rows) {
        std::sort(row.begin(), row.end());
        row.erase(std::unique(row.begin(), row.end()), row.end());
        ends += row.size();
    }
    folded.create(n, ends / 2);
    folded.srcPtr[0] = 0;
    for (unsigned v = 0; v < n; ++v) {
        folded.degree[v] = rows[v].size();
        folded.srcPtr[v+1] = folded.srcPtr[v] + rows[v].size();
        if (!rows[v].empty())
            std::copy(rows[v].begin(), rows[v].end(), folded.dst + folded.srcPtr[v]);
    }
    return count;
}

// Return min(cap, optimum), or any feasible size <= goal for decision calls.
unsigned search(CSRGraph g, std::vector<int> degree, unsigned cap, unsigned goal) {
    ++mvcNodes;
    if (!g.vertexNum || !cap) return 0;
    unsigned cost = 0;
    // A reduction can replace the current graph without adding a stack frame.
    auto release = [](CSRGraph* part) { part->del(); delete part; };
    std::unique_ptr<CSRGraph, decltype(release)> owned(nullptr, release);
    for (;;) {
        unsigned last = g.vertexNum - 1;
        leafReductionRule(g, degree.data(), &cost, 0, last);
        if (cost >= cap) return cap;
        if (highDegreeReductionRule(g, degree.data(), &cost, cap, 0, last)) continue;
        if (triangleReductionRule(g, degree.data(), &cost, 0, last)) continue;

        Vertices active;
        unsigned pivot = 0;
        std::uint64_t ends = 0;
        for (unsigned v = 0; v < g.vertexNum; ++v) {
            if (degree[v] <= 0) continue;
            if (active.empty() || degree[v] > degree[pivot]) pivot = v;
            active.push_back(v);
            ends += degree[v];
        }
        if (active.empty()) return cost;
        unsigned budget = cap - cost;
        if (ends > 2ULL * (budget - 1) * degree[pivot]) return cap;

        unsigned n = active.size();
        if (DominanceRule(g, degree.data(), &cost, 0, last)) continue;
        if (lpReductionRule(g, degree.data(), &cost, 0, last)) continue;
        // At the matching reduction fixed point the bipartite double
        // cover has a perfect matching. Each original cover vertex
        // can cover at most two matched edges, giving ceil(n/2).
        if ((n + 1) / 2 >= budget) return cap;
        const unsigned cliqueBound = cliqueLowerBound(g, degree.data(), {}, 0, last);
        if (cliqueBound >= budget) return cap;

        CSRGraph folded;
        unsigned offset = foldPaths(g, active, degree, folded);
        if (!offset) {
            if (uncofinedVertexReductionRule(g, degree.data(), &cost, 0, last)) continue;
            if (std::any_of(active.begin(), active.end(),
                            [&](unsigned v) { return degree[v] <= 8; }))
                offset = LocalReductions().apply(g, active, degree, folded);
        }
        if (offset) {
            owned.reset(new CSRGraph(folded));
            cost += offset;
            if (cost >= cap) return cap;
            if (!folded.vertexNum) return cost;
            g = folded;
            degree.assign(g.degree, g.degree + g.vertexNum);
            continue;
        }

        // Recheck the same lower bound after tightening the incumbent.
        cap = std::min(cap, cost + coverUpperBound(g, active, degree));
        if (cap <= goal) return cap;
        budget = cap - cost;
        if ((n + 1) / 2 >= budget || cliqueBound >= budget) return cap;

        if (n <= 4096 &&
            unsigned(cycleLowerBound(g, degree.data(), 0, last)) >= budget) return cap;

        std::vector<Vertices> groups;
        if (weightedCoverBound(g, active, degree, groups) >= budget) return cap;
        if (mvcNodes == 1 && repairRepresentatives(g, groups))
            return cost + n - groups.size();
        if (n - groups.size() + 1 == budget) {
            if (propagateGroups(g, groups, degree, cost)) continue;
            if (reduceColorSymmetry(g, groups, degree, cost)) continue;
            // Focus binary MVC decisions on the most constrained group.
            const auto& group = *std::min_element(groups.begin(), groups.end(),
                [](const Vertices& a,const Vertices& b){return a.size()<b.size();});
            pivot = *std::max_element(group.begin(),group.end(),
                [&](unsigned a,unsigned b){return degree[a]<degree[b];});
            if (group.size()==1) {
                for (unsigned e=g.srcPtr[pivot]; e<g.srcPtr[pivot+1]; ++e)
                    deleteVertex(g,g.dst[e],degree.data(),&cost);
                continue;
            }
        }

        // A mirror u has N(v) minus N(u) forming a clique. There is an
        // optimum containing v and all its mirrors, or containing all N(v).
        Vertices neighborhood, mirrors;
        std::vector<bool> seen(g.vertexNum, false);
        seen[pivot] = true;
        for (unsigned e = g.srcPtr[pivot]; e < g.srcPtr[pivot+1]; ++e) {
            unsigned u = g.dst[e];
            if (degree[u] > 0) { neighborhood.push_back(u); seen[u] = true; }
        }
        for (unsigned u : neighborhood)
            for (unsigned e = g.srcPtr[u]; e < g.srcPtr[u+1]; ++e) {
                unsigned w = g.dst[e];
                if (degree[w] <= 0 || seen[w]) continue;
                seen[w] = true;
                Vertices difference;
                bool clique = true;
                for (unsigned x : neighborhood) {
                    if (std::binary_search(g.dst + g.srcPtr[w], g.dst + g.srcPtr[w+1], x))
                        continue;
                    // Reject the candidate as soon as two missing neighbors are nonadjacent.
                    for (unsigned y : difference) {
                        if (!std::binary_search(g.dst + g.srcPtr[x], g.dst + g.srcPtr[x+1], y)) {
                            clique = false;
                            break;
                        }
                    }
                    if (!clique) break;
                    difference.push_back(x);
                }
                if (clique) mirrors.push_back(w);
            }

        // Either include the pivot or exclude it and include every neighbor.
        auto include = degree;
        unsigned taken = 0;
        deleteVertex(g, pivot, include.data(), &taken);
        for (unsigned v : mirrors) deleteVertex(g, v, include.data(), &taken);
        unsigned best = cap;
        if (taken < budget)
            best = cost + taken + search(g, std::move(include), budget - taken,
                                         goal > cost + taken ? goal - cost - taken : 0);
        if (best <= goal || cost + degree[pivot] >= best) return best;
        taken = 0;
        for (unsigned e = g.srcPtr[pivot]; e < g.srcPtr[pivot+1]; ++e)
            deleteVertex(g, g.dst[e], degree.data(), &taken);
        return cost + taken + search(g, std::move(degree), best - cost - taken,
                                      goal > cost + taken ? goal - cost - taken : 0);
    }
}
}

unsigned int sequentialCover(CSRGraph graph, unsigned cap, unsigned goal) {
    mvcNodes = 0;
    unsigned result = 0;
    if (graph.vertexNum) {
        std::vector<int> degree(graph.degree, graph.degree + graph.vertexNum);
        // A loop forces its endpoint. Remove it before using simple-graph rules.
        for (unsigned v = 0; v < graph.vertexNum; ++v)
            if (degree[v] > 0 && std::binary_search(graph.dst + graph.srcPtr[v],
                    graph.dst + graph.srcPtr[v+1], v))
                deleteVertex(graph, v, degree.data(), &result);
        if (result < cap)
            cap = std::min(cap, result + preprocessingCover(graph, degree));
        if (result < cap)
            result += search(graph, std::move(degree), cap - result, goal > result ? goal - result : 0);
    }
    graph.del();
#ifdef SEQUENTIAL_MAIN
    fprintf(stderr, "MVC_TREE nodes=%llu\n",
            (unsigned long long)mvcNodes);
#endif
    return std::min(result, cap);
}

unsigned int Sequential(CSRGraph graph, unsigned int minimum) {
    return sequentialCover(graph, std::min(graph.vertexNum, minimum), 0);
}
