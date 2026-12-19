#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <numeric>
#include <random>
#include <unordered_map>
#include <vector>

namespace matching_blocks {
using Row = std::vector<unsigned>;
using Mask = std::uint64_t;
inline unsigned count(Mask m) { return __builtin_popcountll(m); }
inline Mask lowBits(unsigned n) { return n == 64 ? ~Mask(0) : (Mask(1)<<n)-1; }

struct Components {
    Row parent;
    explicit Components(unsigned n) : parent(n) { std::iota(parent.begin(), parent.end(), 0); }
    unsigned root(unsigned v) {
        while (parent[v] != v) { parent[v] = parent[parent[v]]; v = parent[v]; }
        return v;
    }
    void join(unsigned a, unsigned b) { parent[root(a)] = root(b); }
};

struct Profile {
    Mask available;
    unsigned cost;
    std::uint32_t selected; // A cover of the block's actual matching edges.
};
struct Block {
    unsigned pairs = 0;
    Row internal; // Endpoint masks adjacent to internal cliques.
    std::vector<std::pair<unsigned,unsigned>> boundary; // terminal ID, required endpoint mask
    std::vector<Profile> profiles;
};
struct Half {
    Mask hitLo = 0, hitHi = 0, disabled = 0;
    std::uint32_t selected = 0;
    unsigned extra = 0;
};

// Tabulate a bounded block by splitting its endpoint mask in half. Each
// matching edge has three possible covers. Joining the half tables checks
// every cover, including covers taking both endpoints. Retain one witness
// per boundary mask at minimum cost.
inline bool tabulate(Block& b) {
    if (b.pairs > 16 || b.internal.size() > 128) return false;
    std::array<Half,32> effect{};
    for (unsigned j=0; j<b.internal.size(); ++j)
        for (unsigned v=0; v<2*b.pairs; ++v) if (b.internal[j] & (1u<<v))
            (j<64 ? effect[v].hitLo : effect[v].hitHi) |= Mask(1)<<(j%64);
    Mask all = 0;
    for (auto [id,required] : b.boundary) {
        all |= Mask(1)<<id;
        for (unsigned v=0; v<2*b.pairs; ++v) if (required & (1u<<v))
            effect[v].disabled |= Mask(1)<<id;
    }
    auto halfTable = [&](unsigned first, unsigned end) {
        std::vector<Half> states(1);
        for (unsigned p=first; p<end; ++p) {
            std::vector<Half> next;
            next.reserve(states.size()*3);
            unsigned v=2*p;
            for (const auto& s : states) for (unsigned choice=1; choice<=3; ++choice) {
                Half entry=s;
                entry.selected |= std::uint32_t(choice)<<v;
                entry.extra += choice==3;
                for (unsigned j=0; j<2; ++j) {
                    const auto& e=effect[v+j];
                    if (choice & (1u<<j)) { entry.hitLo |= e.hitLo; entry.hitHi |= e.hitHi; }
                    else entry.disabled |= e.disabled;
                }
                next.push_back(entry);
            }
            states=std::move(next);
        }
        return states;
    };
    auto left=halfTable(0,b.pairs/2), right=halfTable(b.pairs/2,b.pairs);
    std::unordered_map<Mask,Profile> table;
    for (const auto& a:left) for (const auto& c:right) {
        Mask available=all & ~(a.disabled|c.disabled);
        unsigned cost=a.extra+c.extra+b.internal.size()-count(a.hitLo|c.hitLo)-count(a.hitHi|c.hitHi);
        if (cost>b.pairs) continue; // Taking every matching endpoint dominates it.
        auto it=table.find(available);
        if (it==table.end() || cost<it->second.cost)
            table[available]={available,cost,a.selected|c.selected};
        if (table.size()>8192) return false;
    }
    std::vector<Profile> ordered;
    for (auto& item:table) ordered.push_back(item.second);
    std::sort(ordered.begin(),ordered.end(),[](auto a,auto c) {
        if (a.cost!=c.cost) return a.cost<c.cost;
        if (count(a.available)!=count(c.available)) return count(a.available)>count(c.available);
        return a.available<c.available;
    });
    for (const Profile& p:ordered) {
        if (std::none_of(b.profiles.begin(),b.profiles.end(),[&](const Profile& q) {
                return (q.available&p.available)==p.available;
            })) b.profiles.push_back(p);
    }
    return !b.profiles.empty();
}

class CoverSearch {
    const std::vector<Block*>& blocks;
    Mask terminals;
    unsigned best;
    unsigned long long& nodes;
    Row suffixMin, equivalent;

    void select(unsigned i, unsigned first, unsigned paid, Mask covered) {
        const auto& profiles=blocks[i]->profiles;
        Row candidates;
        for (unsigned j=first; j<profiles.size(); ++j) {
            if (paid+profiles[j].cost+suffixMin[i+1]>=best) break;
            candidates.push_back(j);
        }
        if (!candidates.empty()) branch(i,candidates,paid,covered);
    }
    void branch(unsigned i, const Row& choices, unsigned paid, Mask covered) {
        const auto& profiles=blocks[i]->profiles;
        if (paid+profiles[choices.front()].cost+suffixMin[i+1]>=best) return;
        if (i+1==blocks.size()) {
            // With a single block left its table gives the exact completion cost.
            for (unsigned j:choices) {
                const auto& p=profiles[j];
                best=std::min(best,paid+p.cost+count(terminals & ~(covered|p.available)));
            }
            return;
        }
        if (choices.size()==1) {
            unsigned j=choices.front();
            const auto& p=profiles[j];
            // Identical boundary tables permit exchanging the two local covers.
            unsigned first=equivalent[i+1] ? j : 0;
            select(i+1,first,paid+p.cost,covered|p.available);
            return;
        }
        ++nodes;
        const auto diff=profiles[choices.front()].selected ^ profiles[choices.back()].selected;
        // Different retained profiles have distinct concrete endpoint covers.
        unsigned pivot=__builtin_ctz(diff);
        Row include,exclude;
        for (unsigned j:choices)
            ((profiles[j].selected & (1u<<pivot)) ? include : exclude).push_back(j);
        branch(i,include,paid,covered);
        branch(i,exclude,paid,covered);
    }
public:
    CoverSearch(const std::vector<Block*>& b, Mask t, unsigned long long& visited)
        : blocks(b),terminals(t),best(count(t)),nodes(visited),suffixMin(b.size()+1),equivalent(b.size()) {
        for (unsigned i=b.size(); i>0; --i) suffixMin[i-1]=suffixMin[i]+b[i-1]->profiles.front().cost;
        best+=suffixMin[0]; // Cheapest covers and every boundary clique paid in full.
        for (unsigned i=1;i<b.size();++i) {
            const auto& a=b[i-1]->profiles; const auto& c=b[i]->profiles;
            equivalent[i]=a.size()==c.size() && std::equal(a.begin(),a.end(),c.begin(),[](auto x,auto y) {
                return x.cost==y.cost && x.available==y.available;
            });
        }
    }
    unsigned solve() {
        // A cheapest local replacement, conditioned on the other block covers,
        // gives a feasible incumbent for the binary MVC tree.
        std::mt19937 rng(37);
        Row pick(blocks.size());
        for(unsigned start=0;start<16;++start) {
            for(unsigned i=0;i<blocks.size();++i) pick[i]=rng()%blocks[i]->profiles.size();
            for(unsigned pass=0;pass<3;++pass) for(unsigned i=0;i<blocks.size();++i) {
                unsigned paid=0; Mask covered=0;
                for(unsigned k=0;k<blocks.size();++k) if(k!=i) {
                    const auto& p=blocks[k]->profiles[pick[k]];paid+=p.cost;covered|=p.available;
                }
                unsigned score=~0u;
                for(unsigned j=0;j<blocks[i]->profiles.size();++j) {
                    const auto& p=blocks[i]->profiles[j];
                    unsigned value=paid+p.cost+count(terminals & ~(covered|p.available));
                    if(value<score){score=value;pick[i]=j;}
                }
                best=std::min(best,score);
            }
        }
        select(0,0,0,0);
        return best;
    }
};

// A terminal clique uses private matching edges. On such an edge, taking
// the far endpoint satisfies all its adjacent two-vertex cliques. To omit
// a terminal vertex for free, its near endpoint must instead be taken and
// all corresponding outside neighbors covered. If no option works, taking
// the whole terminal clique is feasible and costs exactly one extra vertex.
inline bool solve(unsigned pairs, const std::vector<Row>& groups, unsigned& optimum,
                  unsigned long long& nodes) {
    if (pairs<2 || pairs>1024 || groups.size()>8192) return false;
    std::vector<Row> incident(2*pairs);
    for(unsigned i=0;i<groups.size();++i) for(unsigned v:groups[i]) incident[v].push_back(i);
    std::vector<bool> leaf(pairs),drop(groups.size());
    Row terminals;
    for(unsigned i=0;i<groups.size();++i) {
        const auto& group=groups[i];
        if(group.size()<2 || !std::all_of(group.begin(),group.end(),[&](unsigned v){
            return incident[v].size()==1 && !incident[v^1].empty() &&
                std::all_of(incident[v^1].begin(),incident[v^1].end(),[&](unsigned j){return groups[j].size()==2;});
        })) continue;
        for(unsigned v:group){if(leaf[v/2])return false;leaf[v/2]=true;}
        terminals.push_back(i);drop[i]=true;
    }
    if(terminals.empty())return false;
    Components core(pairs);
    std::vector<std::vector<Row>> needs(terminals.size());
    for(unsigned t=0;t<terminals.size();++t) for(unsigned v:groups[terminals[t]]) {
        Row outside;
        for(unsigned j:incident[v^1]) {
            const auto& bridge=groups[j]; unsigned w=bridge[0]==(v^1)?bridge[1]:bridge[0];
            if(leaf[w/2] || drop[j]) return false;
            outside.push_back(w);drop[j]=true;
        }
        for(unsigned w:outside)core.join(outside.front()/2,w/2);
        needs[t].push_back(std::move(outside));
    }
    for(unsigned i=0;i<groups.size();++i) if(!drop[i]) {
        for(unsigned v:groups[i]) {
            if(leaf[v/2])return false;
            core.join(groups[i].front()/2,v/2);
        }
    }
    Row owner(pairs,pairs),local(pairs),rootId(pairs,pairs);
    std::vector<Block> blocks;
    for(unsigned p=0;p<pairs;++p) if(!leaf[p]){
        unsigned& id=rootId[core.root(p)];
        if(id==pairs){id=blocks.size();blocks.emplace_back();}
        owner[p]=id;local[p]=blocks[id].pairs++;
        if(blocks[id].pairs>16 || blocks.size()>16)return false;
    }
    auto bits=[&](const Row& row){
        unsigned mask=0;for(unsigned v:row)mask |= 1u<<(2*local[v/2]+(v&1));return mask;
    };
    for(unsigned i=0;i<groups.size();++i) if(!drop[i])
        blocks[owner[groups[i].front()/2]].internal.push_back(bits(groups[i]));
    Components regions(blocks.size());
    for(const auto& opts:needs){
        Row seen;
        for(const auto& opt:opts){
            unsigned id=owner[opt.front()/2];
            if(std::find(seen.begin(),seen.end(),id)!=seen.end())return false;
            seen.push_back(id);regions.join(seen.front(),id);
        }
    }
    Row width(blocks.size());
    for(const auto& opts:needs){
        unsigned region=regions.root(owner[opts.front().front()/2]);
        unsigned t=width[region]++;
        if(t>=64)return false;
        for(const auto& opt:opts)blocks[owner[opt.front()/2]].boundary.emplace_back(t,bits(opt));
    }
    for(Block& b:blocks) if(!tabulate(b))return false;
    unsigned value=0;
    for(unsigned i=0;i<blocks.size();++i) if(regions.root(i)==i){
        std::vector<Block*> members;
        for(unsigned j=0;j<blocks.size();++j) if(regions.root(j)==i)members.push_back(&blocks[j]);
        value+=CoverSearch(members,lowBits(width[i]),nodes).solve();
    }
    optimum=value;
    return true;
}
}
