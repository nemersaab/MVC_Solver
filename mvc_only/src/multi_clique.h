#pragma once
#include "CSRGraphRep.h"
#include <algorithm>
#include "checked_cover.h"
#include <vector>
#include <cstdint>
#include <random>
#include <numeric>
#include <cstdio>

namespace multi_clique {
using Row = std::vector<int>;
struct Search {
    int n, copies = 0, best = 0;
    unsigned long long nodes = 0, limit = 3000000;
    std::vector<Row> adj, group, membership;
    Row count, live, saved, path, witness;
    std::vector<unsigned char> edge;
    bool has(int u, int v) const { return edge[u * n + v]; }

    // Every edge with a complete common neighborhood defines one
    // maximal clique. Build and deduplicate those cliques only.
    bool prepare(CSRGraph g) {
        n = g.vertexNum;
        if (n < 4 || n > 256)
            return false;
        adj.resize(n);
        edge.resize(n * n);
        for (int v = 0; v < n; v++) {
            if (g.degree[v] > 12)
                return false;
            for (unsigned e = g.srcPtr[v]; e < g.srcPtr[v + 1]; e++) {
                int w = g.dst[e];
                if (w == v || has(v, w))
                    return false;
                edge[v * n + w] = 1;
                adj[v].push_back(w);
            }
        }
        for (int v = 0; v < n; v++)
            for (int w : adj[v])
                if (v < w) {
                    Row c{v, w};
                    for (int u : adj[v])
                        if (has(w, u))
                            c.push_back(u);
                    bool clique = true;
                    for (int x : c)
                        for (int y : c)
                            if (x < y && !has(x, y))
                                clique = false;
                    if (clique) {
                        std::sort(c.begin(), c.end());
                        group.push_back(c);
                    }
                }
        std::sort(group.begin(), group.end());
        group.erase(std::unique(group.begin(), group.end()), group.end());
        membership.resize(n);
        for (int j = 0; j < (int)group.size(); j++) {
            for (int v : group[j])
                membership[v].push_back(j);
            count.push_back(group[j].size());
        }
        copies = membership[0].size();
        if (copies < 2 || copies > 4)
            return false;
        for (auto &r : membership)
            if ((int)r.size() != copies)
                return false;
        live.assign(n, 1);
        avail = group.size();
        return true;
    }
    int avail = 0;
    void drop(int v) {
        saved.push_back(v);
        live[v] = 0;
        for (int j : membership[v])
            if (!--count[j])
                --avail;
    }
    void restore(int mark) {
        while ((int)saved.size() > mark) {
            int v = saved.back();
            saved.pop_back();
            live[v] = 1;
            for (int j : membership[v])
                if (!count[j]++)
                    ++avail;
        }
    }
    // best is the number of vertices omitted from a feasible cover.
    // Each further omission consumes one slot in each incident clique.
    // Weighted clique bound. Give each clique integer copies and fill
    // missing vertex coverage with singleton copies. Every omission
    // uses at least demand copies, with at most one per clique.
    bool weighted(int need, int &pivot) {
        constexpr int unit = 4096;
        const int demand = copies * unit;
        int mult[1024], momentum[1024] = {}, price[256] = {};
        int jlist[1024], len = 0, vlist[256], vn = 0;
        for (int j = 0; j < (int)group.size(); j++)
            if (count[j]) {
                jlist[len++] = j;
                mult[j] = unit;
            }
        for (int v = 0; v < n; v++)
            if (live[v])
                vlist[vn++] = v;
        // The copy counts are heuristic. Give extra copies to cliques
        // containing undercovered vertices, retaining part of the previous
        // adjustment. Only the checked integer sum below can prune a branch.
        for (int pass = 0; pass < 200; pass++) {
            std::int64_t missing = 0, weight = 0;
            for (int i = 0; i < vn; i++) {
                int v = vlist[i], gap = demand;
                for (int j : membership[v])
                    gap -= mult[j];
                missing += std::max(gap, 0);
                price[v] = std::clamp(gap + 50, 0, 150);
            }
            for (int i = 0; i < len; i++) {
                int j = jlist[i];
                weight += mult[j];
                int gain = -150;
                for (int v : group[j])
                    if (live[v])
                        gain += price[v];
                int delta = (momentum[j] * 9) / 10 + gain / 3;
                mult[j] = std::max(0, mult[j] + delta);
                momentum[j] = mult[j] ? delta : 0;
            }
            if (weight + missing < need * demand)
                return true;
        }
        int hi = -1;
        for (int i = 0; i < vn; i++) {
            int v = vlist[i], score = 0;
            for (int j : membership[v])
                score += mult[j] * (6 / count[j]);
            if (score > hi) {
                hi = score;
                pivot = v;
            }
        }
        return false;
    }
    void visit(int omitted) {
        if (omitted + avail / copies <= best || nodes >= limit)
            return;
        ++nodes;
        if (!avail) {
            best = omitted;
            witness = path;
            return;
        }
        int v = -1;
        if (weighted(best + 1 - omitted, v))
            return;
        // Exclude v and force its neighbors, then include v.
        int mark = saved.size();
        drop(v);
        int cut = saved.size();
        for (int w : adj[v])
            if (live[w])
                drop(w);
        path.push_back(v);
        visit(omitted + 1);
        path.pop_back();
        restore(cut);
        visit(omitted);
        restore(mark);
    }
    void improve() {
        std::mt19937 rng(39019);
        Row p(n), hits(n), tabu(n), bad(n), options(n);
        std::iota(p.begin(), p.end(), 0);
        int next = 0;
        for (int step = 1; step <= 300000 && best < (int)group.size() / copies; step++) {
            if (!next || step % 25000 == 0) {
                next = best + 1;
                std::iota(p.begin(), p.end(), 0);
                std::shuffle(p.begin(), p.end(), rng);
                std::fill(hits.begin(), hits.end(), 0);
                std::fill(live.begin(), live.end(), 1);
                for (int j = 0; j < next; j++) {
                    live[p[j]] = 0;
                    for (int w : adj[p[j]])
                        hits[w]++;
                }
            }
            int b = 0;
            for (int j = 0; j < next; j++)
                if (hits[p[j]])
                    bad[b++] = j;
            if (!b) {
                for (int j = 0; j < next; j++)
                    for (int k = 0; k < j; k++)
                        if (p[j] == p[k] || has(p[j], p[k]))
                            return;
                best = next;
                witness.assign(p.begin(), p.begin() + next);
                next = 0;
                continue;
            }
            int index = bad[rng() % b], old = p[index];
            for (int w : adj[old])
                --hits[w];
            int low = n + 1, num = 0;
            for (int v = 0; v < n; v++)
                if (live[v]) {
                    int score = hits[v] + (tabu[v] > step ? 7 : 0);
                    if (score < low) {
                        low = score;
                        num = 0;
                    }
                    if (score == low)
                        options[num++] = v;
                }
            int v = options[rng() % num];
            p[index] = v;
            live[v] = 0;
            live[old] = 1;
            tabu[old] = step + 2 + rng() % 11 + b / 2;
            for (int w : adj[v])
                ++hits[w];
        }
        std::fill(live.begin(), live.end(), 1);
    }
    void seed() {
        std::mt19937 rng(679);
        Row p(n);
        std::iota(p.begin(), p.end(), 0);
        for (int i = 0; i < 30000 && best < (int)group.size() / copies; ++i) {
            std::shuffle(p.begin(), p.end(), rng);
            Row next;
            if (i % 16) {
                for (int v : p)
                    if (!live[v] && (rng() % 100) < 80)
                        next.push_back(v);
            }
            std::fill(live.begin(), live.end(), 1);
            int k = 0;
            auto omit = [&](int v) {
                if (live[v] == 1) {
                    live[v] = 0;
                    ++k;
                    for (int w : adj[v])
                        live[w] = 2;
                }
            };
            for (int v : next)
                omit(v);
            for (int v : p)
                omit(v);
            if (k > best) {
                best = k;
                witness.clear();
                for (int v : p)
                    if (!live[v])
                        witness.push_back(v);
            }
        }
        std::fill(live.begin(), live.end(), 1);
    }
};
inline bool solve(CSRGraph g, unsigned &answer, unsigned long long &nodes) {
    Search s;
    if (!s.prepare(g))
        return false;
    s.seed();
    s.improve();
    s.visit(0);
    nodes += s.nodes;
    if (s.nodes >= s.limit)
        return false; // unfinished search never certifies a result
    std::vector<char> omitted(s.n);
    for (int v : s.witness)
        omitted[v] = 1;
    if (!checkedCover(g, omitted, s.n - s.best))
        return false;
    answer = s.n - s.best;
    return true;
}
} // namespace multi_clique
