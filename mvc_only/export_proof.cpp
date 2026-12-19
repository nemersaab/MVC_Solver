// Optional proof exporter for the small-graph multiple-clique bound.
// Reads an upper-bound witness, never the dataset's reference answers.
// The independent Python checker validates the graph, witness and tree.
#include "src/multi_clique.h"
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

using namespace std;
struct Proof : multi_clique::Search {
    ofstream out;
    void put(unsigned x) {
        if (x > 65535)
            throw runtime_error("16-bit output overflow");
        out.put(char(x & 255));
        out.put(char(x >> 8));
    }
    void leaf(const vector<int> &weights, int demand) {
        put(0);
        put(demand);
        for (int w : weights)
            put(min(w, demand));
    }
    void prove(int need) {
        if (need <= 0)
            throw runtime_error("A better cover was found");
        ++nodes;
        if (avail < copies * need) {
            vector<int> w;
            for (int c : count)
                w.push_back(c > 0);
            leaf(w, copies);
            return;
        }
        const int demand = copies * 4096;
        vector<int> w(group.size()), change(group.size()), price(n);
        for (size_t j = 0; j < w.size(); j++)
            if (count[j])
                w[j] = 4096;
        int v = -1;
        for (int step = 0; step < 200; step++) {
            long long total = accumulate(w.begin(), w.end(), 0LL);
            for (int x = 0; x < n; x++)
                if (live[x]) {
                    int gap = demand;
                    for (int j : membership[x])
                        gap -= w[j];
                    total += max(0, gap);
                    price[x] = clamp(gap + 50, 0, 150);
                }
            if (total < need * demand) {
                leaf(w, demand);
                return;
            }
            for (size_t j = 0; j < w.size(); j++)
                if (count[j]) {
                    int gain = -150;
                    for (int x : group[j])
                        if (live[x])
                            gain += price[x];
                    change[j] = change[j] * 9 / 10 + gain / 3;
                    w[j] = max(0, w[j] + change[j]);
                    if (!w[j])
                        change[j] = 0;
                }
        }
        int top = -1;
        for (int x = 0; x < n; x++)
            if (live[x]) {
                int score = 0;
                for (int j : membership[x])
                    score += w[j] * (6 / count[j]);
                if (score > top) {
                    top = score;
                    v = x;
                }
            }
        if (v < 0)
            throw runtime_error("No pivot");
        put(v + 1);
        int mark = saved.size();
        drop(v);
        int cut = saved.size();
        for (int x : adj[v])
            if (live[x])
                drop(x);
        prove(need - 1);
        restore(cut);
        prove(need);
        restore(mark);
    }
};

int main(int argc, char **argv) {
    if (argc != 4) {
        cerr << "usage: export graph.gr cover.sol output.proof\n";
        return 2;
    }
    ifstream input(argv[1]), solution(argv[2]);
    string a, b;
    int n, m, k, size;
    if (!(input >> a >> b >> n >> m) || a != "p" || b != "td" || n < 1 || n > 256)
        return 2;
    if (!(solution >> a >> b >> size >> k) || size != n || k < 0 || k > n)
        return 2;
    vector<vector<int>> rows(n);
    for (int i = 0; i < m; i++) {
        int u, v;
        if (!(input >> u >> v) || u < 1 || v < 1 || u > n || v > n)
            return 2;
        rows[u - 1].push_back(v - 1);
        rows[v - 1].push_back(u - 1);
    }
    CSRGraph g;
    g.create(n, m);
    unsigned t = 0;
    for (int v = 0; v < n; v++) {
        sort(rows[v].begin(), rows[v].end());
        g.srcPtr[v] = t;
        g.degree[v] = rows[v].size();
        for (int w : rows[v])
            g.dst[t++] = w;
    }
    g.srcPtr[n] = t;
    Proof p;
    if (!p.prepare(g))
        return 2;
    g.del();
    p.out.exceptions(ios::badbit | ios::failbit);
    p.out.open(argv[3], ios::binary);
    p.put(n);
    p.put(p.group.size());
    for (auto &c : p.group) {
        p.put(c.size());
        for (int v : c)
            p.put(v + 1);
    }
    p.prove(n - k + 1);
    p.out.close();
    cout << "Recorded " << p.nodes << " proof records for " << argv[1] << "\n";
}
