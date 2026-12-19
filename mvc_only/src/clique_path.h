#pragma once
#include "CSRGraphRep.h"
#include <algorithm>
#include <set>
#include <vector>

namespace clique_path {
using Neighbors = std::set<unsigned>;
using Rows = std::vector<Neighbors>;

inline void erase(Rows& rows, unsigned v) {
    for (unsigned w : rows[v]) rows[w].erase(v);
    rows[v].clear();
}

inline void join(Rows& rows, unsigned v, unsigned w) {
    rows[v].insert(w);
    rows[w].insert(v);
}

inline bool clique(const Rows& rows, const Neighbors& group) {
    for (unsigned u : group)
        for (unsigned v : group)
            if (u < v && !rows[u].count(v)) return false;
    return true;
}

// On a-x-y-b, x and y have degree two. Replacing the path with edge ab
// costs one cover vertex. If neither endpoint was taken, exchange an
// internal vertex for a before projecting the cover onto the shorter graph.
// When the remaining neighbors of a and b are disjoint cliques, the funnel
// on ab removes a,b for one more vertex and joins those cliques.
inline unsigned mergeCliques(Rows& rows, unsigned x, unsigned y) {
    unsigned a = *rows[x].begin() == y ? *rows[x].rbegin() : *rows[x].begin();
    unsigned b = *rows[y].begin() == x ? *rows[y].rbegin() : *rows[y].begin();
    if (a == b || rows[a].count(b) || rows[a].size() > 32 || rows[b].size() > 32)
        return 0;
    Neighbors left = rows[a], right = rows[b];
    left.erase(x);
    right.erase(y);
    for (unsigned u : left) if (right.count(u)) return 0;
    if (!clique(rows, left) || !clique(rows, right)) return 0;
    erase(rows, x);
    erase(rows, y);
    erase(rows, a);
    erase(rows, b);
    for (unsigned u : left)
        for (unsigned v : right) join(rows, u, v);
    left.insert(right.begin(), right.end());
    // Adjacent vertices with identical closed neighborhoods are interchangeable.
    // At least one of the two belongs to an optimum, so force the duplicate.
    unsigned cost = 2;
    for (unsigned u : left) {
        if (rows[u].empty()) continue;
        for (unsigned v : left) {
            if (u >= v || !rows[u].count(v) || rows[u].size() != rows[v].size()) continue;
            if (std::all_of(rows[u].begin(), rows[u].end(),
                    [&](unsigned w) { return w == v || rows[v].count(w); })) {
                erase(rows, v);
                ++cost;
            }
        }
    }
    return cost;
}

// Returns tau(input) - tau(reduced). A zero return leaves reduced untouched.
inline unsigned reduce(CSRGraph input, CSRGraph& reduced) {
    Rows rows(input.vertexNum);
    for (unsigned v = 0; v < input.vertexNum; ++v)
        for (unsigned e = input.srcPtr[v]; e < input.srcPtr[v+1]; ++e) {
            if (input.dst[e] == v) return 0;
            rows[v].insert(input.dst[e]);
        }
    unsigned cost = 0;
    for (unsigned x = 0; x < rows.size(); ++x) {
        if (rows[x].size() != 2) continue;
        // The reduction can erase both current neighbors.
        const Neighbors neighbors = rows[x];
        for (unsigned y : neighbors)
            if (x < y && rows[y].size() == 2) {
                unsigned offset = mergeCliques(rows, x, y);
                cost += offset;
                if (offset) break;
            }
    }
    if (!cost) return 0;
    // Shorten the remaining length-three paths before folding single centers.
    for (unsigned x = 0; x < rows.size(); ++x) {
        if (rows[x].size() != 2) continue;
        const Neighbors neighbors = rows[x];
        for (unsigned y : neighbors) {
            if (rows[y].size() != 2) continue;
            unsigned a = *neighbors.begin() == y ? *neighbors.rbegin() : *neighbors.begin();
            unsigned b = *rows[y].begin() == x ? *rows[y].rbegin() : *rows[y].begin();
            if (a == b) continue;
            erase(rows, x);
            erase(rows, y);
            join(rows, a, b);
            ++cost;
            break;
        }
    }
    for (unsigned v = 0; v < rows.size(); ++v) {
        if (rows[v].size() != 2) continue;
        unsigned a = *rows[v].begin(), b = *rows[v].rbegin();
        if (rows[a].count(b)) continue;
        // Keep the clique member's ID when possible to preserve clique ordering.
        Neighbors rest = rows[b];
        rest.erase(v);
        if (rest.size() <= 32 && clique(rows, rest)) std::swap(a, b);
        erase(rows, v);
        const Neighbors outside = rows[b];
        erase(rows, b);
        for (unsigned w : outside) join(rows, a, w);
        ++cost;
    }
    std::vector<unsigned> index(rows.size());
    unsigned n = 0, ends = 0;
    for (unsigned v = 0; v < rows.size(); ++v)
        if (!rows[v].empty()) { index[v] = n++; ends += rows[v].size(); }
    reduced.create(n, ends / 2);
    unsigned pos = 0;
    for (unsigned v = 0; v < rows.size(); ++v) {
        if (rows[v].empty()) continue;
        unsigned i = index[v];
        reduced.srcPtr[i] = pos;
        reduced.degree[i] = rows[v].size();
        for (unsigned w : rows[v]) reduced.dst[pos++] = index[w];
    }
    reduced.srcPtr[n] = pos;
    return cost;
}
}
