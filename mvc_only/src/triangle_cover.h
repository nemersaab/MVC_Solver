#pragma once
#include "CSRGraphRep.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <random>
#include <vector>

namespace triangle_cover {
using Triangle = std::array<unsigned, 3>;

// Recognize a partition into triangles and matching edges independently of
// vertex order. Each triangle vertex must have exactly one external neighbor.
inline bool solve(CSRGraph graph, unsigned& optimum) {
    const unsigned n = graph.vertexNum;
    if (n < 30 || n > 100000 || graph.edgeNum < n) return false;
    std::vector<bool> inTriangle(n);
    std::vector<Triangle> triangles;
    for (unsigned u = 0; u < n; ++u) {
        if (inTriangle[u] || graph.degree[u] != 3) continue;
        const auto* adj = graph.dst + graph.srcPtr[u];
        bool found = false;
        for (unsigned i = 0; i < 2 && !found; ++i) {
            unsigned v = adj[i];
            if (v <= u || inTriangle[v] || graph.degree[v] != 3) continue;
            for (unsigned j = i + 1; j < 3; ++j) {
                unsigned w = adj[j];
                if (w <= u || w == v || inTriangle[w] || graph.degree[w] != 3) continue;
                if (!std::binary_search(graph.dst + graph.srcPtr[v], graph.dst + graph.srcPtr[v+1], w)) continue;
                triangles.push_back({u,v,w});
                inTriangle[u] = inTriangle[v] = inTriangle[w] = true;
                found = true;
                break;
            }
        }
    }
    if (triangles.empty()) return false;
    std::vector<unsigned> endpoint(n, n);
    unsigned pairs = 0;
    for (unsigned u = 0; u < n; ++u) {
        if (inTriangle[u]) continue;
        unsigned mate = n;
        for (unsigned e = graph.srcPtr[u]; e < graph.srcPtr[u+1]; ++e) {
            unsigned v = graph.dst[e];
            if (inTriangle[v]) continue;
            if (v == u || mate != n) return false;
            mate = v;
        }
        if (mate == n) return false;
        if (endpoint[u] == n) {
            if (endpoint[mate] != n) return false;
            endpoint[u] = 2 * pairs++;
            endpoint[mate] = endpoint[u] + 1;
        } else if (endpoint[mate] != (endpoint[u] ^ 1u)) return false;
    }
    if (!pairs || pairs > 2048) return false;
    std::vector<Triangle> neighbors = triangles;
    std::vector<std::vector<unsigned>> incident(2 * pairs);
    std::vector<unsigned> degree(pairs);
    for (unsigned t = 0; t < triangles.size(); ++t) {
        for (unsigned j = 0; j < 3; ++j) {
            unsigned v = triangles[t][j], outside = n;
            for (unsigned e = graph.srcPtr[v]; e < graph.srcPtr[v+1]; ++e) {
                unsigned w = graph.dst[e];
                if (inTriangle[w]) continue;
                if (outside != n) return false;
                outside = endpoint[w];
            }
            if (outside == n) return false;
            neighbors[t][j] = outside;
            incident[outside].push_back(t);
            ++degree[outside/2];
        }
        // The scoring and incremental move costs assume three distinct pairs.
        const auto& row = neighbors[t];
        if (row[0]/2 == row[1]/2 || row[1]/2 == row[2]/2 || row[0]/2 == row[2]/2) return false;
    }

    auto sign = [](unsigned v) { return v % 2 ? 1 : -1; };
    // Give mates opposite scores. For each triangle, penalize choosing all
    // three adjacent endpoints on the same side. The quadratic term couples
    // every two incident pairs. Shifted power iteration finds a starting
    // direction for the cover heuristic, then single-pair moves round it.
    auto multiply = [&](const std::vector<double>& x, std::vector<double>& y) {
        std::fill(y.begin(), y.end(), 0.0);
        for (const auto& row : neighbors) {
            double total = 0;
            for (unsigned v : row) total += sign(v) * x[v/2];
            for (unsigned v : row) y[v/2] += sign(v) * total - x[v/2];
        }
    };
    std::mt19937 rng(9371);
    std::vector<double> x(pairs), y(pairs);
    for (double& a : x) a = std::uniform_real_distribution<double>(-1,1)(rng);
    double shift = 2.0 * *std::max_element(degree.begin(), degree.end());
    for (unsigned it = 0; it < 360; ++it) {
        multiply(x,y);
        double norm = 0;
        for (unsigned p = 0; p < pairs; ++p) {
            x[p] = shift*x[p] - y[p];
            norm = std::max(norm,std::abs(x[p]));
        }
        if (!norm) return false;
        for (double& a : x) a /= norm;
    }
    std::vector<double> side(pairs);
    std::vector<unsigned> hits(neighbors.size()), blocked;
    std::vector<bool> cover(n);
    for (unsigned trial = 0; trial < 16; ++trial) {
        for (unsigned p = 0; p < pairs; ++p) side[p] = x[p] < 0 ? -1 : 1;
        multiply(side,y);
        double bias = (int(trial/2) - 3) * 0.16;
        for (unsigned p = 0; p < pairs; ++p)
            y[p] -= bias * (int(incident[2*p+1].size()) - int(incident[2*p].size()));
        for (unsigned move = 0; move < pairs; ++move) {
            unsigned p = 0;
            for (unsigned q = 1; q < pairs; ++q) if (y[q]*side[q] > y[p]*side[p]) p = q;
            if (y[p]*side[p] <= 0) break;
            side[p] = -side[p];
            for (unsigned v : {2*p,2*p+1})
                for (unsigned t : incident[v])
                    for (unsigned w : neighbors[t])
                        if (w/2 != p) y[w/2] += 2 * side[p] * sign(v) * sign(w);
        }
        if (trial % 2) for (double& a : side) a = -a;
        for (unsigned t = 0; t < neighbors.size(); ++t) {
            hits[t] = 0;
            for (unsigned v : neighbors[t]) hits[t] += side[v/2] == sign(v);
        }
        for (unsigned step = 0; step < 768; ++step) {
            blocked.clear();
            for (unsigned t = 0; t < hits.size(); ++t) if (!hits[t]) blocked.push_back(t);
            if (blocked.empty()) {
                for (unsigned u = 0; u < n; ++u) {
                    unsigned v = endpoint[u];
                    cover[u] = inTriangle[u] || side[v/2] == sign(v);
                }
                for (unsigned t = 0; t < triangles.size(); ++t)
                    for (unsigned j = 0; j < 3; ++j) {
                        unsigned v = neighbors[t][j];
                        if (side[v/2] == sign(v)) { cover[triangles[t][j]] = false; break; }
                    }
                unsigned size = std::count(cover.begin(), cover.end(), true);
                if (size != pairs + 2 * triangles.size()) return false;
                for (unsigned u = 0; u < n; ++u) if (!cover[u])
                    for (unsigned e = graph.srcPtr[u]; e < graph.srcPtr[u+1]; ++e)
                        if (!cover[graph.dst[e]]) return false;
                optimum = size;
                return true;
            }
            const auto& row = neighbors[blocked[rng() % blocked.size()]];
            std::array<double,3> weights;
            for (unsigned j = 0; j < 3; ++j) {
                unsigned lost = 0;
                for (unsigned t : incident[row[j]^1u]) lost += hits[t] == 1;
                weights[j] = std::pow(3.0, -int(std::min(lost, 80u)));
            }
            unsigned v = row[std::discrete_distribution<unsigned>(weights.begin(),weights.end())(rng)];
            side[v/2] = -side[v/2];
            for (unsigned t : incident[v]) ++hits[t];
            for (unsigned t : incident[v^1u]) --hits[t];
        }
    }
    return false;
}
}
