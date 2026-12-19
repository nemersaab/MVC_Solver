#pragma once
#include "matching_blocks.h"
#include <algorithm>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <limits>
#include <set>
#include <random>
#include <vector>

namespace partition_bound {
// Reverse the private-edge reductions to reconstruct a cover on the
// original matching, including vertices whose cliques were merged.
struct MatchingHistory {
    using Row = std::vector<unsigned>;
    struct Step { unsigned endpoint; Row otherOptions; };
    Row original;
    std::vector<Step> steps;
    std::vector<char> lift(const Row& reduced, unsigned size) const {
        std::vector<char> chosen(size);
        for (unsigned v:reduced) chosen[original[v]]=1;
        for (auto it=steps.rbegin();it!=steps.rend();++it) {
            bool canOmit=std::any_of(it->otherOptions.begin(),it->otherOptions.end(),
                                     [&](unsigned v){return chosen[v];});
            chosen[it->endpoint ^ unsigned(canOmit)]=1;
        }
        return chosen;
    }
};
// Reduce matching edges before branching, keeping only the external neighbors
// of each clique. Duplicate neighbors represent interchangeable clique vertices.
inline unsigned reduceMatching(unsigned& pairs, std::vector<std::vector<unsigned>>& groups, MatchingHistory* history=nullptr) {
    std::vector<std::set<unsigned>> incident(2*pairs);
    std::vector<std::vector<unsigned>> live(groups.size());
    std::vector<unsigned> pending;
    std::vector<bool> removed(pairs);
    unsigned fixed = 0;
    auto insert = [&](unsigned id, std::vector<unsigned> row) {
        std::sort(row.begin(), row.end());
        row.erase(std::unique(row.begin(), row.end()), row.end());
        for (unsigned v : row)
            if (!(v&1) && std::binary_search(row.begin(), row.end(), v+1)) return;
        if (row.empty()) { ++fixed; return; }
        for (unsigned v : row) {
            incident[v].insert(id);
            pending.push_back(v/2);
        }
        live[id] = std::move(row);
    };
    auto erase = [&](unsigned id) {
        for (unsigned v : live[id]) {
            incident[v].erase(id);
            pending.push_back(v/2);
        }
        live[id].clear();
    };
    for (unsigned id = 0; id < groups.size(); ++id) insert(id, std::move(groups[id]));
    for (unsigned i = 0; i < pairs; ++i) pending.push_back(i);
    while (!pending.empty()) {
        unsigned i = pending.back(), u = 2*i, v = u+1;
        pending.pop_back();
        if (removed[i]) continue;
        if (incident[u].empty() || incident[v].empty()) {
            // Take the endpoint useful to the other cliques. Its mate can be omitted.
            if (history) history->steps.push_back({incident[u].empty()?v:u,{}});
            auto& side = incident[u].empty() ? incident[v] : incident[u];
            while (!side.empty()) erase(*side.begin());
        } else if (incident[u].size()==1 && incident[v].size()==1) {
            // Each end joins exactly one clique. When either clique already
            // admits an omission, take the end needed by the other clique.
            // Otherwise one extra cover vertex is necessary and sufficient.
            // The merged clique has exactly this same excess cost.
            unsigned a = *incident[u].begin(), b = *incident[v].begin();
            std::vector<unsigned> joined;
            for (unsigned x : live[a]) if (x != u) joined.push_back(x);
            if (history) history->steps.push_back({u,joined});
            for (unsigned x : live[b]) if (x != v) joined.push_back(x);
            erase(a);
            erase(b);
            insert(a, std::move(joined));
        } else continue;
        removed[i] = true;
    }
    std::vector<unsigned> index(2*pairs);
    unsigned count = 0;
    for (unsigned i = 0; i < pairs; ++i) if (!removed[i]) {
        if (history) {
            history->original.push_back(2*i);
            history->original.push_back(2*i+1);
        }
        index[2*i] = 2*count;
        index[2*i+1] = 2*count+1;
        ++count;
    }
    pairs = count;
    groups.clear();
    for (auto& row : live) if (!row.empty()) {
        for (unsigned& v : row) v = index[v];
        groups.push_back(std::move(row));
    }
    return fixed;
}

// Construct covers on the reduced graph. Each swap keeps one endpoint of
// a matching edge in the cover. A clique with no covered external neighbor
// can always be paid for in full, giving a feasible upper bound at every step.
inline unsigned improveMatchingCover(unsigned pairs, const std::vector<std::vector<unsigned>>& groups,
                                     unsigned best, std::chrono::steady_clock::time_point deadline) {
    if (!best || groups.empty()) return 0;
    std::vector<std::vector<unsigned>> incident(2*pairs);
    for (unsigned c = 0; c < groups.size(); ++c)
        for (unsigned v : groups[c]) incident[v].push_back(c);
    std::mt19937 random(119);
    std::vector<unsigned> hits(groups.size()), blocked, pos(groups.size()), last(2*pairs);
    std::vector<int> weight(groups.size(), 1);
    std::vector<unsigned char> selected(2*pairs);
    unsigned period = std::max(30000u, 50*pairs);
    for (unsigned step = 0;; ++step) {
        if (step % 256 == 0 && std::chrono::steady_clock::now() >= deadline) return best;
        if (step % period == 0) {
            for (unsigned v = 0; v < 2*pairs; v += 2) {
                selected[v] = random() % 2;
                selected[v+1] = !selected[v];
            }
            blocked.clear();
            std::fill(weight.begin(), weight.end(), 1);
            for (unsigned c = 0; c < groups.size(); ++c) {
                hits[c] = 0;
                for (unsigned v : groups[c]) hits[c] += selected[v];
                if (!hits[c]) { pos[c] = blocked.size(); blocked.push_back(c); }
            }
        }
        if (blocked.empty()) return 0;
        best = std::min(best, unsigned(blocked.size()));
        // Taking one more endpoint can let several blocked cliques omit
        // a vertex. This particular cover costs only one extra vertex.
        if (best > 1 && blocked.size() <= 8) {
            for (unsigned v : groups[blocked.front()]) {
                unsigned repaired = 0;
                for (unsigned c : incident[v]) repaired += !hits[c];
                best = std::min(best, unsigned(blocked.size()) + 1 - repaired);
            }
        }
        const auto& candidates = groups[blocked[random()%blocked.size()]];
        unsigned chosen = candidates[random()%candidates.size()];
        int top = std::numeric_limits<int>::min();
        for (unsigned v : candidates) {
            int gain = 0;
            for (unsigned c : incident[v]) if (!hits[c]) gain += weight[c];
            for (unsigned c : incident[v^1]) if (hits[c] == 1) gain -= weight[c];
            if (gain > top || (gain == top && last[v] < last[chosen])) {
                chosen = v;
                top = gain;
            }
        }
        if (top <= 0) {
            for (unsigned c : blocked) ++weight[c];
            if (random()%5 == 0) chosen = candidates[random()%candidates.size()];
        }
        selected[chosen] = true;
        selected[chosen^1] = false;
        last[chosen] = last[chosen^1] = step;
        for (unsigned c : incident[chosen]) if (hits[c]++ == 0) {
            unsigned moved = blocked.back();
            blocked[pos[c]] = moved;
            pos[moved] = pos[c];
            blocked.pop_back();
        }
        for (unsigned c : incident[chosen^1]) if (--hits[c] == 0) {
            pos[c] = blocked.size();
            blocked.push_back(c);
        }
    }
}
// One side of the graph consists of disjoint edges. On the other side,
// each vertex belongs to a clique and has one neighbor on the edge side.
// The baseline cover costs one vertex per edge and |C|-1 per clique.
// A double-covered edge or a clique with no possible omission costs one more.
class PairCliqueSearch {
    enum State : unsigned char { undecided, taken, omitted };
    struct Clique {
        std::vector<unsigned> neighbors;
        unsigned pending = 0, selected = 0, pendingXor = 0;
    };
    std::vector<Clique> cliques;
    std::vector<std::vector<unsigned>> incident;
    std::vector<State> state;
    std::vector<unsigned> trail, demand;
    std::vector<int> influence;
    unsigned excess = 0, best;
    unsigned long long visits = 0;

    // Maintain the unique pending neighbor when a clique can still be
    // covered at baseline in only one way. Influence affects pivot order.
    void account(const Clique& c, int sign) {
        if (c.selected) return;
        if (!c.pending) {
            if (sign > 0) ++excess; else --excess;
            return;
        }
        if (c.pending == 1) {
            if (sign > 0) ++demand[c.pendingXor]; else --demand[c.pendingXor];
        }
        int weight = sign * (256 >> std::min(c.pending, 8u));
        for (unsigned u : c.neighbors) if (state[u] == undecided) influence[u] += weight;
    }

    void change(unsigned v, State next) {
        State previous = state[v];
        bool assign = next != undecided;
        if (state[v ^ 1] == taken) {
            if (next == taken) ++excess;
            if (previous == taken) --excess;
        }
        for (unsigned id : incident[v]) account(cliques[id], -1);
        state[v] = next;
        for (unsigned id : incident[v]) {
            Clique& c = cliques[id];
            if (assign) --c.pending; else ++c.pending;
            if (next == taken) ++c.selected;
            if (previous == taken) --c.selected;
            c.pendingXor ^= v;
            account(c, 1);
        }
    }

    void setVertex(unsigned v, State next) {
        assert(state[v] == undecided);
        trail.push_back(v);
        change(v, next);
        // Omitting v forces its mate into the cover. Its adjacent clique
        // vertices are thereby ineligible for omission, as recorded in change.
        if (next == omitted && state[v ^ 1] == undecided) {
            trail.push_back(v ^ 1);
            change(v ^ 1, taken);
        }
    }

    void undo(size_t mark) {
        while (trail.size() > mark) {
            change(trail.back(), undecided);
            trail.pop_back();
        }
    }

    void visit() {
        ++visits;
        for (;;) {
            unsigned bound = excess;
            // A singleton demand requires this endpoint to be taken. If
            // both ends must be taken (or one is already taken), either
            // their edge pays an extra unit or a demanding clique pays it.
            // A singleton belongs to just one endpoint, so these charges
            // on distinct edges are disjoint.
            for (unsigned v = 0; v < state.size(); v += 2) {
                bool left = demand[v] || state[v] == taken;
                bool right = demand[v+1] || state[v+1] == taken;
                if (left && right && (demand[v] || demand[v+1])) ++bound;
            }
            if (bound >= best) return;
            bool tight = excess + 1 == best;
            bool changed = false;
            for (unsigned v = 0; v < state.size(); ++v) {
                if (state[v] != undecided) continue;
                if (demand[v]) {
                    // If v were omitted, the demanding clique would be
                    // entirely covered. Take v and omit its clique neighbor
                    // instead. This exchange costs at most one on either side.
                    setVertex(v, taken);
                    changed = true;
                } else if (!influence[v] || (tight && state[v ^ 1] == taken)) {
                    setVertex(v, omitted);
                    changed = true;
                }
                if (excess >= best) return;
            }
            if (changed) continue;
            unsigned pivot = state.size();
            std::int64_t bestScore = -1;
            for (unsigned v = 0; v < state.size(); ++v) {
                if (state[v] != undecided) continue;
                const auto score = std::int64_t(influence[v] + 1) *
                    (state[v ^ 1] == undecided ? influence[v ^ 1] + 1 : 1);
                if (score > bestScore || (score == bestScore && influence[v] > influence[pivot])) {
                    bestScore = score;
                    pivot = v;
                }
            }
            // Decide whether paying for the second endpoint is worthwhile
            // before opening a fresh matching edge. Once the extra budget is
            // spent, the remaining mates are forced by the incumbent.
            for (unsigned v = 0; v < state.size(); ++v) {
                if (state[v] == undecided && state[v ^ 1] == taken) {
                    pivot = v;
                    break;
                }
            }
            if (pivot == state.size()) {
                best = excess;
                return;
            }
            size_t mark = trail.size();
            setVertex(pivot, taken);
            visit();
            undo(mark);
            if (bound >= best) return;
            setVertex(pivot, omitted);
            visit();
            undo(mark);
            return;
        }
    }

public:
    // Endpoint indices 2i and 2i+1 name the two vertices of matching edge i.
    PairCliqueSearch(unsigned pairs, const std::vector<std::vector<unsigned>>& neighbors,
                     unsigned feasibleExcess)
        : incident(2*pairs), state(2*pairs, undecided), demand(2*pairs),
          influence(2*pairs), best(feasibleExcess) {
        for (auto row : neighbors) {
            std::sort(row.begin(), row.end());
            row.erase(std::unique(row.begin(), row.end()), row.end());
            // A clique attached to both ends of one edge can always omit
            // a vertex, since every cover takes at least one of those ends.
            if (std::any_of(row.begin(), row.end(), [&](unsigned v) {
                    return !(v & 1) && std::binary_search(row.begin(), row.end(), v+1);
                })) continue;
            Clique c;
            c.neighbors = std::move(row);
            c.pending = c.neighbors.size();
            for (unsigned v : c.neighbors) {
                incident[v].push_back(cliques.size());
                c.pendingXor ^= v;
            }
            account(c, 1);
            cliques.push_back(std::move(c));
        }
    }
    unsigned solve(unsigned long long& nodes) {
        visit();
        nodes += visits;
        return best;
    }
};

struct MatchingKernel {
    bool ready = false;
    unsigned pairs = 0, baseline = 0, upperExcess = 0;
    std::vector<std::vector<unsigned>> neighbors;

    bool solve(unsigned& optimum, unsigned long long& nodes) const {
        if (!ready) return false;
        unsigned blockCost = 0;
        if (matching_blocks::solve(pairs, neighbors, blockCost, nodes)) {
            optimum = baseline + blockCost;
            return true;
        }
        unsigned upper = improveMatchingCover(pairs, neighbors, upperExcess,
            std::chrono::steady_clock::now() + std::chrono::seconds(pairs > 600 ? 75 : 12));
        if (!upper) {
            optimum = baseline;
            return true;
        }
        // Very large kernels fall back to the general MVC tree. Do not
        // run a separate feasibility search for a tight endpoint assignment.
        if (pairs > 600) return false;
        PairCliqueSearch search(pairs, neighbors, upper);
        optimum = baseline + search.solve(nodes);
        return true;
    }
};
}
