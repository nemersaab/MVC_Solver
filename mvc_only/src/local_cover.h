#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <map>
#include <set>
#include <vector>
#include <iterator>

// Lower bounds for the reduced matching/clique graph. Each local block
// consists of at most four matching edges and all cliques attached solely
// to them. For every partial cover store the minimum excess cost and
// the vertices common to all cheapest completions. Overlapping block
// bounds are never added together.
namespace local_cover {
using Row = std::vector<unsigned>;
using Rows = std::vector<Row>;
struct Entry {
    unsigned char cost = 255, common = 0;
};
struct Block {
    Row edges;
    std::array<Entry, 256> table;
    // The three covers of an edge are left only, right only, and both.
    // For each fully covered clique with no possible omission pay one.
    void enumerate(const Row &attachments, unsigned i = 0, unsigned cover = 0, unsigned extra = 0) {
        if (i < edges.size()) {
            for (unsigned pick = 1; pick <= 3; pick++)
                enumerate(attachments, i + 1, cover | (pick << (2 * i)), extra + (pick == 3));
            return;
        }
        for (unsigned mask : attachments)
            extra += !(cover & mask);
        extra = std::min(extra, 254u);
        for (unsigned subset = 0; subset < (1u << edges.size()); subset++) {
            unsigned code = 0;
            for (unsigned j = 0; j < edges.size(); j++)
                if (subset & (1u << j))
                    code |= cover & (3u << (2 * j));
            auto &e = table[code];
            if (extra < e.cost) {
                e.cost = extra;
                e.common = cover;
            } else if (extra == e.cost)
                e.common &= cover;
        }
    }
};

class Search {
    unsigned pairs;
    const Rows &neighbors;
    std::vector<Block> blocks;
    Rows incident, external;
    Row picked, trail, order;
    bool dynamic = false;
    unsigned long long visits = 0;
    unsigned limit;
    bool select(unsigned p, unsigned cover) {
        if (picked[p])
            return picked[p] == cover;
        picked[p] = cover;
        trail.push_back(p);
        return true;
    }
    // At the partition lower bound a block must attain zero excess.
    // An endpoint in every such local cover is forced by this bound.
    bool reduce(const Block &b) {
        unsigned code = 0;
        for (unsigned i = 0; i < b.edges.size(); i++)
            code |= picked[b.edges[i]] << (2 * i);
        const auto &e = b.table[code];
        if (e.cost)
            return false;
        for (unsigned i = 0; i < b.edges.size(); i++) {
            unsigned common = (e.common >> (2 * i)) & 3;
            if (common && !select(b.edges[i], common))
                return false;
        }
        return true;
    }
    bool covered(unsigned v) const { return picked[v / 2] & (1u << (v % 2)); }
    bool update(unsigned head) {
        while (head < trail.size()) {
            unsigned p = trail[head++];
            for (unsigned id : incident[p])
                if (!reduce(blocks[id]))
                    return false;
            for (unsigned c : external[p]) {
                unsigned options = 0, last = 0;
                for (unsigned v : neighbors[c]) {
                    if (covered(v)) {
                        options = 2;
                        break;
                    }
                    if (!picked[v / 2]) {
                        last = v;
                        if (++options == 2)
                            break;
                    }
                }
                if (!options)
                    return false;
                if (options == 1 && !select(last / 2, 1u << (last % 2)))
                    return false;
            }
        }
        return true;
    }
    bool choose(unsigned &pivot, unsigned &first) {
        if (!dynamic) {
            for (unsigned p : order)
                if (!picked[p]) {
                    pivot = p;
                    break;
                }
            return true;
        }
        Row value(2 * pairs);
        for (;;) {
            std::fill(value.begin(), value.end(), 0);
            for (auto &c : neighbors) {
                bool done = false;
                unsigned open = 0;
                for (unsigned v : c) {
                    if (covered(v)) {
                        done = true;
                        break;
                    }
                    open += !picked[v / 2];
                }
                if (done)
                    continue;
                if (!open)
                    return false;
                for (unsigned v : c)
                    if (!picked[v / 2])
                        value[v] += 256u >> std::min(8u, open);
            }
            unsigned mark = trail.size();
            for (unsigned p = 0; p < pairs; p++)
                if (!picked[p]) {
                    if (value[2 * p] && !value[2 * p + 1])
                        select(p, 1);
                    if (value[2 * p + 1] && !value[2 * p])
                        select(p, 2);
                }
            if (mark == trail.size())
                break;
            if (!update(mark))
                return false;
        }
        std::uint64_t best = 0;
        for (unsigned p = 0; p < pairs; p++)
            if (!picked[p]) {
                auto score = std::uint64_t(value[2 * p]) * value[2 * p + 1];
                if (score > best) {
                    best = score;
                    pivot = p;
                    first = value[2 * p + 1] > value[2 * p] ? 2 : 1;
                }
            }
        return true;
    }
    // Explicitly count the cost of the constructed cover on the kernel.
    // Each uncovered attachment forces its clique neighbor into the cover.
    bool check() const {
        for (auto &c : neighbors) {
            bool canOmit = false;
            for (unsigned v : c)
                if (covered(v) || (!picked[v / 2] && v % 2 == 0)) {
                    canOmit = true;
                    break;
                }
            if (!canOmit)
                return false;
        }
        for (unsigned mask : picked)
            if (mask > 2)
                return false;
        return true;
    }
    bool visit() {
        if (visits >= limit)
            return false;
        ++visits;
        unsigned pivot = pairs, first = 2;
        if (!choose(pivot, first))
            return false;
        if (pivot == pairs)
            return check();
        // Include or exclude the left endpoint. Paying for both already
        // exceeds this target. Unfinished probes fall back to general MVC.
        unsigned mark = trail.size();
        for (unsigned cover : {first, 3 - first}) {
            select(pivot, cover);
            if (update(mark) && visit())
                return true;
            while (trail.size() > mark) {
                picked[trail.back()] = 0;
                trail.pop_back();
            }
        }
        return false;
    }

  public:
    Search(unsigned n, const Rows &c, unsigned budget = 200000)
        : pairs(n), neighbors(c), incident(n), external(n), picked(n), limit(budget) {}
    Row cover() const {
        Row result;
        for (unsigned p = 0; p < pairs; p++)
            result.push_back(2 * p + (picked[p] == 2));
        return result;
    }
    bool run(unsigned long long &nodes) {
        if (!pairs || pairs > 8192 || neighbors.size() > 50000)
            return false;
        std::map<Row, Rows> groups;
        std::map<std::pair<unsigned, unsigned>, Rows> shared;
        std::set<Row> regions;
        for (unsigned id = 0; id < neighbors.size(); id++) {
            Row s;
            for (unsigned v : neighbors[id]) {
                if (v / 2 >= pairs || (!s.empty() && v / 2 <= s.back()))
                    return false;
                s.push_back(v / 2);
            }
            if (s.empty())
                return false;
            if (s.size() > 4) {
                for (unsigned p : s)
                    external[p].push_back(id);
                continue;
            }
            groups[s].push_back(neighbors[id]);
            regions.insert(s);
        }
        for (auto &g : groups)
            if (g.first.size() == 3) {
                auto &t = g.first;
                for (unsigned i = 0; i < 3; i++)
                    for (unsigned j = 0; j < i; j++)
                        shared[{t[j], t[i]}].push_back(t);
            }
        for (auto &item : shared) {
            auto &ts = item.second;
            if (ts.size() > 64)
                return false;
            for (unsigned i = 0; i < ts.size(); i++)
                for (unsigned j = 0; j < i; j++) {
                    Row together;
                    std::set_union(ts[i].begin(), ts[i].end(), ts[j].begin(), ts[j].end(),
                                   std::back_inserter(together));
                    regions.insert(together);
                }
            if (regions.size() > 50000)
                return false;
        }
        blocks.reserve(regions.size());
        std::vector<bool> dependent(pairs);
        for (auto &s : regions) {
            Row masks;
            for (unsigned subset = 1; subset < (1u << s.size()); subset++) {
                Row key;
                for (unsigned j = 0; j < s.size(); j++)
                    if (subset & (1u << j))
                        key.push_back(s[j]);
                auto it = groups.find(key);
                if (it == groups.end())
                    continue;
                for (auto &c : it->second) {
                    unsigned mask = 0;
                    for (unsigned v : c) {
                        unsigned k = std::lower_bound(s.begin(), s.end(), v / 2) - s.begin();
                        mask |= 1u << (2 * k + v % 2);
                    }
                    masks.push_back(mask);
                }
            }
            blocks.emplace_back();
            Block &b = blocks.back();
            b.edges = s;
            b.enumerate(masks);
            if (!reduce(b))
                return false;
            for (unsigned j = 0; j < s.size(); j++) {
                incident[s[j]].push_back(blocks.size() - 1);
                // Branch first on edges whose cover cannot be recovered
                // from the rest of a tight local cover.
                bool unique = true;
                for (unsigned k = 0; k < (1u << (2 * s.size())); k++)
                    if ((k & (3u << (2 * j))) == 0 && !b.table[k].cost &&
                        !(b.table[k].common & (3u << (2 * j)))) {
                        bool full = true;
                        for (unsigned l = 0; l < s.size(); l++)
                            if (l != j && !(k & (3u << (2 * l))))
                                full = false;
                        if (full) {
                            unique = false;
                            break;
                        }
                    }
                if (unique)
                    dependent[s[j]] = true;
            }
        }
        for (unsigned p = 0; p < pairs; p++)
            if (!incident[p].empty() && !dependent[p])
                order.push_back(p);
        dynamic = order.size() > pairs / 8;
        Row rest;
        for (unsigned p = 0; p < pairs; p++)
            if (dependent[p] || incident[p].empty())
                rest.push_back(p);
        auto degree = [&](unsigned p) { return incident[p].size() + external[p].size(); };
        std::stable_sort(rest.begin(), rest.end(),
                         [&](unsigned a, unsigned b) { return degree(a) > degree(b); });
        order.insert(order.end(), rest.begin(), rest.end());
        bool found = update(0) && visit();
        nodes += visits;
        return found;
    }
};
} // namespace local_cover
