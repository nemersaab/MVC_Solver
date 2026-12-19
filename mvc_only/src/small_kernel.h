#pragma once
#include "CSRGraphRep.h"
#include <array>
#include <algorithm>
#include <cstdint>
#include <vector>
namespace small_kernel {
struct Mask {
    std::array<uint64_t,4> a{};
    void add(int v) {a[v/64]|=uint64_t(1)<<(v%64);}
    void drop(int v) {a[v/64]&=~(uint64_t(1)<<(v%64));}
    bool has(int v) const {return a[v/64]>>(v%64)&1;}
    int count() const {int n=0;for(auto x:a)n+=__builtin_popcountll(x);return n;}
    int first() const {for(int i=0;i<4;++i)if(a[i])return 64*i+__builtin_ctzll(a[i]);return -1;}
    Mask operator&(Mask b) const {for(int i=0;i<4;++i)b.a[i]&=a[i];return b;}
    Mask operator|(Mask b) const {for(int i=0;i<4;++i)b.a[i]|=a[i];return b;}
    Mask minus(Mask b) const {for(int i=0;i<4;++i)b.a[i]=a[i]&~b.a[i];return b;}
};
using Adj=std::array<Mask,256>;
class Search {
public:
    unsigned long long nodes=0;
    int best;
    // Cost is the number of vertices already forced into the cover.
    void visit(Adj& adj,Mask live,int cost) {
        ++nodes;
        for(;;) {
            if(cost>=best)return;
            int pivot=-1,maximum=-1;
            bool changed=false;
            for(Mask todo=live;todo.first()>=0;) {
                int v=todo.first();todo.drop(v);if(!live.has(v))continue;
                Mask nb=live&adj[v];
                int d=nb.count();
                if(d<=2) {
                    live.drop(v);
                    int x=nb.first();
                    if(x<0){changed=true;continue;}
                    if(d==1){live.drop(x);++cost;changed=true;continue;}
                    nb.drop(x);int y=nb.first();live.drop(x);live.drop(y);
                    if(adj[x].has(y)){cost+=2;changed=true;continue;}
                    // Reuse v as the folded vertex. Restore its incident
                    // edges before returning to the sibling branch.
                    Mask orig=adj[v], merged=(adj[x]|adj[y])&live;
                    adj[v]=merged;live.add(v);
                    for(Mask t=merged;t.first()>=0;){int u=t.first();t.drop(u);adj[u].add(v);}
                    // Folding is a reduction inside this search node.
                    --nodes;visit(adj,live,cost+1);
                    for(Mask t=merged;t.first()>=0;){int u=t.first();t.drop(u);adj[u].drop(v);}
                    adj[v]=orig;
                    return;
                }
                if(d>maximum){maximum=d;pivot=v;}
            }
            if(changed)continue;
            if(pivot<0){best=std::min(best,cost);return;}
            // Greedily pack disjoint cliques. Each clique permits one omission.
            Mask remaining=live;int bound=0;
            while(remaining.first()>=0){
                int v=remaining.first();remaining.drop(v);
                Mask candidates=remaining&adj[v];
                while(candidates.first()>=0){int w=candidates.first();remaining.drop(w);++bound;
                    candidates.drop(w);candidates=candidates&adj[w];}
            }
            if(cost+bound>=best)return;
            live.drop(pivot);
            Mask neighbors=live&adj[pivot];
            visit(adj,live,cost+1);
            visit(adj,live.minus(neighbors),cost+neighbors.count());
            return;
        }
    }
};
inline bool solve(CSRGraph g,unsigned& result,unsigned long long& nodes) {
    if(!g.vertexNum || g.vertexNum>256 || *std::max_element(g.degree,g.degree+g.vertexNum)<=12)return false;
    Adj adj{};Mask live;
    int cost=0;
    for(unsigned v=0;v<g.vertexNum;++v){
        for(unsigned e=g.srcPtr[v];e<g.srcPtr[v+1];++e)adj[v].add(g.dst[e]);
        if(adj[v].has(v))++cost;else live.add(v);
    }
    Search search;search.best=g.vertexNum;
    search.visit(adj,live,cost);
    result=search.best;nodes=search.nodes;return true;
}
}

