#pragma once
#include "CSRGraphRep.h"
#include "pair_clique_search.h"
#include "checked_cover.h"
#include "local_cover.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <random>
#include <vector>

namespace partition_bound {
// Swap the omitted vertex of a clique. Score each move by the change in
// uncovered edges and temporarily forbid the reverse move to escape ties.
inline bool repairByTabu(CSRGraph g, const std::vector<std::vector<unsigned>>& groups,
                         const std::vector<unsigned>& owner) {
    if (groups.size() > 512 || g.vertexNum > 4096) return false;
    std::mt19937 random(81);
    std::vector<unsigned> choice(groups.size());
    std::vector<int> hits(g.vertexNum), tabuUntil(g.vertexNum);
    std::vector<int> penalty(g.vertexNum);
    const unsigned groupCount = groups.size();
    std::vector<int> weight;
    bool weighted = false;
    auto update = [&](unsigned v, int delta) {
        for (unsigned e = g.srcPtr[v]; e < g.srcPtr[v+1]; ++e) {
            unsigned w = g.dst[e];
            if (owner[w] == owner[v]) continue;
            hits[w] += delta;
            if (weighted) penalty[w] += delta * weight[owner[v]*groupCount + owner[w]];
        }
    };
    auto addPenalty = [&](unsigned v, unsigned target) {
        ++weight[owner[v]*groupCount + target];
        for (unsigned e = g.srcPtr[v]; e < g.srcPtr[v+1]; ++e)
            if (owner[g.dst[e]] == target) ++penalty[g.dst[e]];
    };
    int conflicts = 0, best = std::numeric_limits<int>::max();
    const bool dense = g.edgeNum > 8ULL*g.vertexNum && groups.size() <= 64 &&
        std::all_of(groups.begin(), groups.end(), [&](const auto& group) {
            return group.size() == groups.front().size();
        });
    const auto deadline = std::chrono::steady_clock::now() +
        std::chrono::seconds(dense ? 750 : 2);
    int stale = 0;
    for (int step = 0;; ++step) {
        if (step % 256 == 0 && std::chrono::steady_clock::now() >= deadline) return false;
        // Give different starting sequences a share of the dense-graph budget.
        // A restart changes candidate generation only. The edge check is shared.
        int phaseStep = step;
        if (dense && step >= 160000) {
            int phase = (step - 160000) / 2500000;
            phaseStep = (step - 160000) % 2500000;
            if (phaseStep == 0) {
                weighted = phase % 2 == 1;
                random.seed(phase == 0 ? 295 : (weighted ? 401 : 217) + (phase-1)/2);
                best = std::numeric_limits<int>::max();
                std::fill(tabuUntil.begin(), tabuUntil.end(), 0);
            }
        }
        if (phaseStep % (weighted ? 100000 : 40000) == 0) {
            std::fill(hits.begin(), hits.end(), 0);
            if (weighted) {
                weight.assign(groupCount*groupCount, 1);
                std::fill(penalty.begin(), penalty.end(), 0);
                stale = 0;
            }
            if (!dense) std::fill(tabuUntil.begin(), tabuUntil.end(), 0);
            conflicts = 0;
            for (unsigned id = 0; id < groups.size(); ++id) {
                const auto& group = groups[id];
                choice[id] = group[random() % group.size()];
                conflicts += hits[choice[id]];
                update(choice[id], 1);
            }
        }
        if (!conflicts) {
            for (unsigned v : choice)
                for (unsigned e = g.srcPtr[v]; e < g.srcPtr[v+1]; ++e) {
                    unsigned w = g.dst[e];
                    if (choice[owner[w]] == w) return false;
                }
            return true;
        }
        if (conflicts < best) { best = conflicts; stale = 0; }
        // On a plateau increase the move cost of repeatedly uncovered edges
        // between the same two cliques. Only unweighted coverage certifies a result.
        if (weighted && ++stale % 20 == 0) {
            for (unsigned v : choice) {
                if (!hits[v]) continue;
                for (unsigned e = g.srcPtr[v]; e < g.srcPtr[v+1]; ++e) {
                    unsigned w = g.dst[e];
                    if (owner[v] < owner[w] && choice[owner[w]] == w) {
                        addPenalty(v, owner[w]);
                        addPenalty(w, owner[v]);
                    }
                }
            }
        }
        int delta = std::numeric_limits<int>::max();
        unsigned next = g.vertexNum, ties = 0;
        for (unsigned old : choice) {
            if (!hits[old]) continue;
            for (unsigned v : groups[owner[old]]) {
                if (v == old) continue;
                int change = hits[v] - hits[old];
                if (tabuUntil[v] > step && conflicts + change >= best) continue;
                if (weighted) change = penalty[v] - penalty[old];
                if (change < delta) { delta = change; next = v; ties = 1; }
                else if (change == delta && random() % ++ties == 0) next = v;
            }
        }
        if (next == g.vertexNum) continue;
        unsigned& old = choice[owner[next]];
        tabuUntil[old] = step + (weighted ? 5 + random()%9 : 3 + random()%13) + conflicts;
        conflicts += hits[next] - hits[old];
        update(old, -1);
        update(next, 1);
        old = next;
    }
}
// In a bipartite graph of cliques, one side may consist entirely of edges.
// Omit one endpoint per edge. In every opposite clique, a vertex with no
// omitted neighbor can then be left out of the cover independently.
inline bool repairPairCover(CSRGraph g, const std::vector<std::vector<unsigned>>& groups,
                            const std::vector<unsigned>& owner,
                            MatchingKernel* kernel = nullptr, unsigned long long* nodes = nullptr) {
    const unsigned n = g.vertexNum;
    std::vector<int> side(groups.size(), -1);
    std::vector<unsigned> mate(n, n), outside(n, n);
    for (unsigned start = 0; start < groups.size(); ++start) {
        if (side[start] >= 0) continue;
        std::vector<unsigned> component{start};
        side[start] = 0;
        bool eligible[] = {true, true};
        for (size_t i = 0; i < component.size(); ++i) {
            unsigned id = component[i];
            int color = side[id];
            if (groups[id].size() != 2) eligible[color] = false;
            for (unsigned v : groups[id]) {
                unsigned externalDegree = 0;
                for (unsigned e = g.srcPtr[v]; e < g.srcPtr[v+1]; ++e) {
                    unsigned w = g.dst[e], other = owner[w];
                    if (other == id) continue;
                    ++externalDegree;
                    outside[v] = w;
                    if (side[other] == color) return false;
                    if (side[other] < 0) {
                        side[other] = 1 - color;
                        component.push_back(other);
                    }
                }
                if (externalDegree != 1) eligible[1-color] = false;
            }
        }
        if (!eligible[0] && !eligible[1]) return false;
        int pairSide = eligible[0] ? 0 : 1;
        for (unsigned id : component) {
            if (side[id] != pairSide) continue;
            const auto& pair = groups[id];
            mate[pair[0]] = pair[1];
            mate[pair[1]] = pair[0];
        }
    }

    std::mt19937 random(81);
    std::vector<char> omitted(n);
    std::vector<unsigned> available(groups.size()), blocked, position(groups.size());
    auto update = [&](unsigned endpoint, bool omit) {
        omitted[endpoint] = omit;
        for (unsigned e = g.srcPtr[endpoint]; e < g.srcPtr[endpoint+1]; ++e) {
            unsigned w = g.dst[e];
            if (w == mate[endpoint]) continue;
            unsigned id = owner[w];
            if (omit && --available[id] == 0) {
                position[id] = blocked.size();
                blocked.push_back(id);
            } else if (!omit && available[id]++ == 0) {
                unsigned last = blocked.back();
                blocked[position[id]] = last;
                position[last] = position[id];
                blocked.pop_back();
            }
        }
    };
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(4);
    unsigned bestBlocked = groups.size();
    for (unsigned step = 0;; ++step) {
        if (step % 256 == 0 && std::chrono::steady_clock::now() >= deadline) {
            if (!kernel) return false;
            std::vector<unsigned> index(n, n);
            unsigned pairs = 0;
            for (const auto& group : groups) {
                if (mate[group.front()] == n) continue;
                index[group[0]] = 2*pairs;
                index[group[1]] = 2*pairs+1;
                ++pairs;
            }
            std::vector<std::vector<unsigned>> neighbors;
            for (const auto& group : groups) {
                if (mate[group.front()] != n) continue;
                neighbors.emplace_back();
                for (unsigned v : group) neighbors.back().push_back(index[outside[v]]);
            }
            // Each observed blocked group can be covered in full. All
            // remaining groups admit one omission, so bestBlocked is a
            // feasible excess above the partition bound.
            const unsigned originalPairs=pairs;
            MatchingHistory history;
            unsigned fixed = reduceMatching(pairs, neighbors,nodes?&history:nullptr);
            if (nodes && !fixed && pairs>600 && pairs<=8192) {
                local_cover::Search blocks(pairs,neighbors);
                if (blocks.run(*nodes)) {
                    const auto chosen=history.lift(blocks.cover(),2*originalPairs);
                    std::fill(omitted.begin(),omitted.end(),false);
                    for (const auto& group:groups) {
                        if (mate[group.front()]!=n) {
                            for(unsigned v:group) omitted[v]=!chosen[index[v]];
                        } else {
                            auto it=std::find_if(group.begin(),group.end(),
                                [&](unsigned v){return chosen[index[outside[v]]];});
                            if(it==group.end())return false;
                            omitted[*it]=1;
                        }
                    }
                    return checkedCover(g,omitted,n-groups.size());
                }
            }
            kernel->pairs = pairs;
            kernel->baseline = n - groups.size() + fixed;
            kernel->upperExcess = std::min(pairs, bestBlocked-fixed);
            kernel->neighbors = std::move(neighbors);
            kernel->ready = true;
            return false;
        }
        if (step % 40000 == 0) {
            std::fill(omitted.begin(), omitted.end(), false);
            blocked.clear();
            for (unsigned i = 0; i < groups.size(); ++i) available[i] = groups[i].size();
            for (const auto& group : groups)
                if (mate[group.front()] != n) update(group[random() % 2], true);
        }
        bestBlocked = std::min(bestBlocked, static_cast<unsigned>(blocked.size()));
        if (blocked.empty()) break;
        const auto& group = groups[blocked[random() % blocked.size()]];
        unsigned chosen = outside[group.front()];
        double total = 0;
        for (unsigned v : group) {
            unsigned endpoint = outside[v], other = mate[endpoint], lost = 0;
            for (unsigned e = g.srcPtr[other]; e < g.srcPtr[other+1]; ++e) {
                unsigned w = g.dst[e];
                if (w != endpoint && available[owner[w]] == 1) ++lost;
            }
            double weight = std::pow(2.45, -int(std::min(lost, 28u)));
            total += weight;
            if (std::generate_canonical<double, 32>(random) * total < weight) chosen = endpoint;
        }
        update(chosen, false);
        update(mate[chosen], true);
    }
    for (const auto& group : groups) {
        if (mate[group.front()] != n) continue;
        auto v = std::find_if(group.begin(), group.end(),
                              [&](unsigned w) { return !omitted[outside[w]]; });
        if (v == group.end()) return false;
        omitted[*v] = true;
    }
    for (unsigned v = 0; v < n; ++v) {
        if (!omitted[v]) continue;
        for (unsigned e = g.srcPtr[v]; e < g.srcPtr[v+1]; ++e)
            if (omitted[g.dst[e]]) return false;
    }
    return true;
}
// A partition into q cliques proves tau >= n-q. Try to match it with
// an actual cover by swapping the omitted vertex within one clique at a time.
inline bool solvePartition(CSRGraph g, unsigned& optimum, MatchingKernel* kernel = nullptr, unsigned long long* nodes = nullptr) {
    using Vertex = unsigned;
    using Clique = std::vector<Vertex>;
    const unsigned n = g.vertexNum;
    if (n < 30 || n > 1000000 || g.edgeNum > 2000000) return false;
    auto adjacent = [&](Vertex v, Vertex w) {
        return std::binary_search(g.dst + g.srcPtr[v], g.dst + g.srcPtr[v+1], w);
    };
    for (Vertex v = 0; v < n; ++v)
        if (g.degree[v] && adjacent(v, v)) return false;

    // Consecutive IDs are only an ordering heuristic. Check every clique edge.
    std::vector<Clique> groups;
    std::vector<unsigned> owner(n, n);
    for (Vertex v = 0; v < n;) {
        Clique group{v++};
        while (v < n && g.degree[v] && std::all_of(group.begin(), group.end(),
                   [&](Vertex w) { return adjacent(v, w); })) group.push_back(v++);
        if (group.size() > 1) {
            for (Vertex w : group) owner[w] = groups.size();
            groups.push_back(std::move(group));
        }
    }
    for (Vertex v = 0; v < n; ++v) {
        if (owner[v] != n) continue;
        unsigned id = groups.size();
        groups.push_back({v});
        owner[v] = id;
        for (unsigned e = g.srcPtr[v]; e < g.srcPtr[v+1]; ++e) {
            Vertex w = g.dst[e];
            if (owner[w] == n) {
                groups.back().push_back(w);
                owner[w] = id;
                break;
            }
        }
    }
    // Spend time on swaps when almost all vertices belong to nontrivial groups.
    unsigned singletons = std::count_if(groups.begin(), groups.end(),
                            [](const Clique& group) { return group.size() == 1; });
    if (singletons * 100 > n) return false;
    if (repairPairCover(g, groups, owner, kernel, nodes) || repairByTabu(g, groups, owner)) {
        optimum = n - groups.size();
        return true;
    }

    std::mt19937 random(81);
    std::vector<char> omitted(n);
    std::vector<int> hits(n), position(n, -1);
    std::vector<Vertex> bad;
    auto refresh = [&](Vertex v) {
        bool conflict = omitted[v] && hits[v] > 0;
        if (conflict && position[v] < 0) {
            position[v] = bad.size();
            bad.push_back(v);
        } else if (!conflict && position[v] >= 0) {
            Vertex last = bad.back();
            bad[position[v]] = last;
            position[last] = position[v];
            bad.pop_back();
            position[v] = -1;
        }
    };
    auto toggle = [&](Vertex v, bool omit) {
        omitted[v] = omit;
        refresh(v);
        for (unsigned e = g.srcPtr[v]; e < g.srcPtr[v+1]; ++e) {
            Vertex w = g.dst[e];
            if (owner[w] == owner[v]) continue;
            hits[w] += omit ? 1 : -1;
            refresh(w);
        }
    };
    for (const Clique& group : groups) toggle(group[random() % group.size()], true);
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::milliseconds(750);
    for (unsigned step = 0; !bad.empty(); ++step) {
        if (step % 256 == 0 && std::chrono::steady_clock::now() >= deadline) return false;
        Vertex old = bad[random() % bad.size()];
        const Clique& group = groups[owner[old]];
        if (group.size() < 2) continue;
        Vertex next = old;
        unsigned ties = 0;
        bool randomMove = random() % 8 == 0;
        for (Vertex w : group) {
            if (w == old) continue;
            if (next == old || (!randomMove && hits[w] < hits[next])) {
                next = w;
                ties = 1;
            } else if ((randomMove || hits[w] == hits[next]) && random() % ++ties == 0) {
                next = w;
            }
        }
        toggle(old, false);
        toggle(next, true);
    }
    // Check the upper-bound witness directly against all original edges.
    for (Vertex v = 0; v < n; ++v) {
        if (!omitted[v]) continue;
        for (unsigned e = g.srcPtr[v]; e < g.srcPtr[v+1]; ++e)
            if (omitted[g.dst[e]]) return false;
    }
    optimum = n - groups.size();
    return true;
}
}
