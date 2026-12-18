#pragma once
#include "vendor/unified/formula.hpp"
#include <array>
#include <map>
#include <numeric>
#include <utility>
#include <stdexcept>
#include <unordered_map>

// SAT models or replayable DRUP only. The partition is a heuristic; no original clause is removed.
// Every proposed assignment is rechecked on the source by CORE and verify.py.
namespace core_separator {
using namespace std;
using toolbox::Input;
using toolbox::Model;
using toolbox::Time;
using toolbox::Clock;
using V = vector<int>;
using F = vector<V>;
struct Stop {};
struct Stats {
    int triples=0, dropped=0, blocks=0, largest=0, cut=0, crossing_xors=0;
    int tables=0, patterns=0, local_calls=0, rejected=0, reused=0, width=0;
    long long nodes=0;
    string reason="idle";
};
struct Limit {
    Time end;
    void check() const { if(Clock::now()>=end) throw Stop{}; }
};
struct Groups {
    V parent, size;
    explicit Groups(int n):parent(n+1),size(n+1,1){iota(parent.begin(),parent.end(),0);}
    int find(int x){while(parent[x]!=x){parent[x]=parent[parent[x]];x=parent[x];}return x;}
    void join(int x,int y){
        x=find(x); y=find(y); if(x==y)return;
        if(size[x]<size[y]||(size[x]==size[y]&&x>y))swap(x,y);
        parent[y]=x;size[x]+=size[y];
    }
};
using Triple=array<int,3>;
struct Partition {
    V label;
    vector<V> vars;
    vector<Triple> parity;
};
inline Partition partition(const Input& f, Limit lim, Stats& stats, bool filter=true){
    Partition r;
    if(f.n<32||f.n>200000||f.cs.size()>1000000){stats.reason="size";return r;}
    vector<V> adj(f.n+1);
    // Canonical triples are sorted by absolute variable by toolbox::parse.
    unordered_map<uint64_t,unsigned> signs;
    signs.reserve(f.cs.size());
    size_t i=0;
    for(const auto& c:f.cs){
        if((++i&511)==0)lim.check();
        if(c.size()!=3){stats.reason="non_ternary";return r;}
        int a=abs(c[0]),b=abs(c[1]),d=abs(c[2]);
        if(!(a<b&&b<d)){stats.reason="order";return r;}
        uint64_t k=(uint64_t(a)<<36)|(uint64_t(b)<<18)|uint64_t(d);
        unsigned& mask=signs[k];
        if(!mask){
            adj[a].push_back(b);adj[a].push_back(d);
            adj[b].push_back(a);adj[b].push_back(d);
            adj[d].push_back(a);adj[d].push_back(b);
        }
        mask|=1u<<((c[0]<0)*4+(c[1]<0)*2+(c[2]<0));
    }
    for(auto [k,bits]:signs){
        if((++i&511)==0)lim.check();
        if((bits&0x69)==0x69||(bits&0x96)==0x96)
            r.parity.push_back({int(k>>36),int((k>>18)&262143),int(k&262143)});
    }
    stats.triples=int(r.parity.size());
    if(stats.triples<2){stats.reason="no_parity";return r;}
    for(auto& row:adj){
        if(row.size()>256){stats.reason="dense";return r;}
        sort(row.begin(),row.end());row.erase(unique(row.begin(),row.end()),row.end());
    }
    lim.check();
    Groups uf(f.n);
    // For each XOR endpoint, count two-hop paths that avoid the triple.
    // Compare the sets of destinations reached through >=2 different neighbors.
    // A weakly supported pair is kept as a constraint, never forced into a group.
    vector<unsigned char> paths(f.n+1),seen(f.n+1);
    V touched; array<V,3> near;
    long long visits=0;
    for(auto t:r.parity){
        if((++i&63)==0)lim.check();
        if(!filter){uf.join(t[0],t[1]);uf.join(t[1],t[2]);continue;}
        for(int p=0;p<3;++p){
            near[p].clear();touched.clear();
            for(int u:adj[t[p]]){
                if(u==t[0]||u==t[1]||u==t[2])continue;
                visits+=adj[u].size();
                if(visits>250000000)throw Stop{};
                for(int w:adj[u]){
                    if(paths[w]==0)touched.push_back(w);
                    if(paths[w]<2&&++paths[w]==2&&w!=t[0]&&w!=t[1]&&w!=t[2]){
                        near[p].push_back(w);seen[w]|=1u<<p;
                    }
                }
            }
            for(int w:touched)paths[w]=0;
        }
        bool omitted=false;
        for(int p=0;p<2;++p)for(int q=p+1;q<3;++q){
            size_t hit=0;
            for(int v:near[p])hit+=bool(seen[v]&(1u<<q));
            if(hit>=3&&4*hit>=min(near[p].size(),near[q].size()))
                uf.join(t[p],t[q]);
            else omitted=true;
        }
        stats.dropped+=omitted;
        for(const auto& row:near)for(int v:row)seen[v]=0;
    }
    // Complete the partition by simultaneous votes. Treat absent variables
    // as free and assign them a default bit at reconstruction.
    vector<V> parts(f.n+1);
    for(int v=1;v<=f.n;++v)if(!adj[v].empty())parts[uf.find(v)].push_back(v);
    V lab(f.n+1),pending;
    for(int id=1;id<=f.n;++id)if(!parts[id].empty()){
        if(parts[id].size()>=16){for(int v:parts[id])lab[v]=id;}
        else pending.push_back(id);
    }
    for(int pass=0;pass<8&&!pending.empty();++pass){
        V next; vector<pair<int,int>> updates;
        for(int id:pending){
            if((++i&255)==0)lim.check();
            map<int,int> votes;
            for(int v:parts[id])for(int u:adj[v])if(lab[u])++votes[lab[u]];
            int best=0,second=0,winner=0;
            for(auto [k,n]:votes){
                if(n>best){second=best;best=n;winner=k;}
                else second=max(second,n);
            }
            if(best>second||(pass==7&&best)) updates.emplace_back(id,winner);
            else next.push_back(id);
        }
        for(auto [id,g]:updates)for(int v:parts[id])lab[v]=g;
        pending.swap(next);
    }
    for(int id:pending)for(int v:parts[id])lab[v]=id;
    V idx(f.n+1,-1);
    r.label.assign(f.n+1,-1);
    for(int v=1;v<=f.n;++v)if(lab[v]){
        int& g=idx[lab[v]];
        if(g<0){g=int(r.vars.size());r.vars.emplace_back();}
        r.vars[g].push_back(v);r.label[v]=g;
        stats.largest=max(stats.largest,int(r.vars[g].size()));
    }
    stats.blocks=int(r.vars.size());
    for(auto [a,b,c]:r.parity)stats.crossing_xors+=(r.label[a]!=r.label[b]||r.label[b]!=r.label[c]);
    for(const auto& c:f.cs)stats.cut+=(r.label[abs(c[0])]!=r.label[abs(c[1])]||
                                          r.label[abs(c[1])]!=r.label[abs(c[2])]);
    lim.check();
    stats.reason="partition";
    return r;
}
} // namespace core_separator

namespace core_separator {
// A local truth-table oracle. Chronological binary Shannon expansion and
// unit propagation only. No clause learning, no backjumps, no external solver.
// Stop unwinds the entire attempt; a partial table can never exclude a row.
class Local {
    const F& clauses;
    int n;
    Limit limit;
    Stats& stats;
    vector<V> occurrences;
    V trail,units,activity;
    Model val;
    int idx(int l) const {return 2*abs(l)+(l<0);}
    bool put(int l){
        int v=abs(l);
        if(val[v]!=-1)return val[v]==(l>0);
        val[v]=l>0;trail.push_back(l);return true;
    }
    void undo(size_t target){
        while(trail.size()>target){val[abs(trail.back())]=-1;trail.pop_back();}
    }
    // Optional proof replay. No derived clause is used to guide the search.
    // Negating the current decisions is RUP at a unit conflict. At a binary
    // split both child clauses imply the parent clause by one unit conflict.
    F* proof=nullptr;
    V globals,decisions;
    bool expand(size_t head){
        bool sat=branch(head);
        if(!sat&&proof){
            if(proof->size()>=80000)throw Stop{};
            V clause;clause.reserve(decisions.size());
            for(int l:decisions)clause.push_back(l>0?-globals[l]:globals[-l]);
            proof->push_back(move(clause));
        }
        return sat;
    }
    bool branch(size_t head){
        if((++stats.nodes&127)==0)limit.check();
        while(head<trail.size()){
            int l=trail[head++];
            for(int j:occurrences[idx(-l)]){
                int last=0;bool live=false;
                for(int q:clauses[j]){
                    int b=val[abs(q)];
                    if(b<0){if(last){live=true;break;}last=q;}
                    else if(b==(q>0)){live=true;break;}
                }
                if(!live&&(!last||!put(last)))return false;
            }
        }
        // Branch on a variable occurring on both sides of short residual clauses.
        fill(activity.begin(),activity.end(),0);
        for(const auto& row:clauses){
            int pending[10],k=0;bool sat=false;
            for(int l:row){
                int b=val[abs(l)];
                if(b<0)pending[k++]=l;
                else if(b==(l>0)){sat=true;break;}
            }
            if(sat)continue;
            if(!k)return false;
            int w=k<=2?10:k==3?2:1;
            for(int t=0;t<k;++t)activity[idx(pending[t])]+=w;
        }
        int lit=0;long long best=0;
        for(int v=1;v<=n;++v)if(val[v]<0){
            int a=activity[idx(v)],b=activity[idx(-v)];
            long long score=1LL*a*b+a+b;
            if(score>best){best=score;lit=a>=b?v:-v;}
        }
        if(!lit)return true;
        size_t mark=trail.size();
        for(int x:{lit,-lit}){
            if(proof)decisions.push_back(x);
            if(put(x)&&expand(mark))return true;
            if(proof)decisions.pop_back();
            undo(mark);
        }
        return false;
    }
public:
    Local(const F& rows,int vars,int width,Limit lim,Stats& st):
        clauses(rows),n(vars),limit(lim),stats(st),occurrences(2*(n+width+1)),
        activity(occurrences.size()),val(n+width+1,-1){
        for(int i=0;i<int(rows.size());++i){
            if(rows[i].empty()||rows[i].size()>10)throw Stop{};
            if(rows[i].size()==1)units.push_back(rows[i][0]);
            for(int l:rows[i])occurrences[idx(l)].push_back(i);
        }
    }
    bool refute(const V& mapping,int state,int width,F& trace){
        undo(0);proof=&trace;globals=mapping;decisions.clear();
        for(int j=0;j<width;++j){
            int lit=(state>>j&1)?n+j+1:-(n+j+1);
            decisions.push_back(lit);put(lit);
        }
        for(int u:units)if(!put(u)){
            V clause;
            for(int l:decisions)clause.push_back(l>0?-globals[l]:globals[-l]);
            trace.push_back(move(clause));return true;
        }
        return !expand(0);
    }
    Model witness(int state,int width){
        undo(0);++stats.local_calls;
        for(int j=0;j<width;++j)if(!put((state>>j&1)?n+j+1:-(n+j+1)))return {};
        for(int u:units)if(!put(u))return {};
        if(!expand(0))return {};
        Model out(n+1,0);
        for(int v=1;v<=n;++v)out[v]=val[v]==1;
        return out;
    }
};

struct Table {
    V external, index, sources;
    vector<Model> bank;
};

// Replay only the dependencies of an empty table. The final block is
// searched again with all its external bits free, ending in the empty clause.
// The independent RUP checker is limited to 10,000 original variables.
inline bool refutation(const vector<F>& bucket, const vector<Table>& tables,
                       const V& order,const vector<V>& vars,int last,Limit lim,Stats& st,F& out){
    V needed(tables.size());needed[last]=1;
    for(auto it=order.rbegin();it!=order.rend();++it)if(needed[*it])
        for(int child:tables[*it].sources)needed[child]=1;
    F trace;
    for(int g:order)if(needed[g]){
        lim.check();const auto& t=tables[g];
        V mapping{0};mapping.insert(mapping.end(),vars[g].begin(),vars[g].end());
        mapping.insert(mapping.end(),t.external.begin(),t.external.end());
        int n=int(vars[g].size()),w=int(t.external.size());
        if(g==last){
            Local local(bucket[g],n+w,0,lim,st);
            if(!local.refute(mapping,0,0,trace)||trace.empty()||!trace.back().empty())return false;
            lim.check();out.swap(trace);return true;
        }
        Local local(bucket[g],n,w,lim,st);
        for(int state=0;state<int(t.index.size());++state)if(t.index[state]<0){
            lim.check();
            if(!local.refute(mapping,state,w,trace))return false;
        }
    }
    return false;
}

inline Model solve(const Input& f,Time stop,Stats& stats,F* proof=nullptr){
    Limit lim{stop};if(proof)proof->clear();
    try {
        auto p=partition(f,lim,stats);
        const int count=int(p.vars.size());
        if(count<2||count>12000||stats.largest>224){stats.reason="block_limit";return {};}
        // Min-degree block elimination, including fill edges for cycles.
        vector<set<int>> adj(count);
        for(auto& c:f.cs)for(int a:c)for(int b:c){
            int x=p.label[abs(a)],y=p.label[abs(b)];
            if(x!=y)adj[x].insert(y);
        }
        set<pair<int,int>> active;
        for(int g=0;g<count;++g)active.emplace(int(adj[g].size()),g);
        V order,rank(count);
        while(!active.empty()){
            lim.check();
            auto [degree,g]=*active.begin();active.erase(active.begin());
            if(degree>10){stats.reason="degree_limit";return {};}
            rank[g]=int(order.size());order.push_back(g);
            for(int a:adj[g]){
                active.erase({int(adj[a].size()),a});
                adj[a].erase(g);
                for(int b:adj[g])if(a!=b)adj[a].insert(b);
                active.emplace(int(adj[a].size()),a);
            }
        }
        vector<F> bucket(count);
        auto add=[&](const V& c){
            int first=count;
            for(int l:c)first=min(first,rank[p.label[abs(l)]]);
            bucket[order[first]].push_back(c);return order[first];
        };
        for(auto& c:f.cs)add(c);
        vector<Table> table(count);
        V position(f.n+1);
        size_t stored=0;
        for(int g:order){
            lim.check();
            const auto& vars=p.vars[g];int n=int(vars.size());
            auto& block=bucket[g];auto& row=table[g];
            if(block.size()>6000){stats.reason="clause_limit";return {};}
            for(int i=0;i<n;++i)position[vars[i]]=i+1;
            for(const V& c:block)for(int l:c)if(p.label[abs(l)]!=g)row.external.push_back(abs(l));
            auto& sep=row.external;
            sort(sep.begin(),sep.end());sep.erase(unique(sep.begin(),sep.end()),sep.end());
            int width=int(sep.size());stats.width=max(stats.width,width);
            if(width>10){stats.reason="width_limit";return {};}
            for(int j=0;j<width;++j)position[sep[j]]=n+j+1;
            V boundary;
            for(int i=0;i<int(block.size());++i){
                bool outside=false;
                for(int& l:block[i]){
                    l=(l>0?1:-1)*position[abs(l)];outside|=abs(l)>n;
                }
                if(outside)boundary.push_back(i);
            }
            Local local(block,n,width,lim,stats);
            const int states=1<<width;
            row.index.assign(states,-1);
            // Reuse a model only if it satisfies every affected clause.
            auto compatible=[&](const Model& m,int s){
                for(int id:boundary){
                    bool sat=false;
                    for(int l:block[id]){
                        int v=abs(l);
                        bool bit=v>n?((s>>(v-n-1))&1):m[v];
                        if(bit==(l>0)){sat=true;break;}
                    }
                    if(!sat)return false;
                }
                return true;
            };
            for(int s=0;s<states;++s){
                lim.check();++stats.patterns;
                for(int k=0;k<int(row.bank.size());++k)if(compatible(row.bank[k],s)){
                    row.index[s]=k;++stats.reused;break;
                }
                if(row.index[s]!=-1)continue;
                Model m=local.witness(s,width);
                if(!m.empty()){
                    stored+=m.size();
                    if(stored>32000000)throw Stop{};
                    row.index[s]=int(row.bank.size());
                    row.bank.push_back(move(m));
                }else ++stats.rejected;
            }
            if(row.bank.empty()){
                stats.reason="empty_projection";
                if(proof&&f.n<=10000&&refutation(bucket,table,order,p.vars,g,lim,stats,*proof))
                    stats.reason="drup";
                return {};
            }
            // Only completed projections can pass exclusions to later buckets.
            // Each used exclusion is re-derived during proof replay.
            for(int s=0;s<states;++s)if(row.index[s]<0){
                V exclude;
                for(int j=0;j<width;++j)exclude.push_back((s>>j&1)?-sep[j]:sep[j]);
                int next=add(exclude);
                auto& sources=table[next].sources;
                if(sources.empty()||sources.back()!=g)sources.push_back(g);
            }
            if(!proof||f.n>10000)F().swap(block);
            ++stats.tables;
        }
        Model answer(f.n+1,0);
        for(auto it=order.rbegin();it!=order.rend();++it){
            lim.check();
            int g=*it;auto& row=table[g];int s=0;
            for(int j=0;j<int(row.external.size());++j)s|=int(answer[row.external[j]])<<j;
            int k=row.index[s];
            if(k<0){stats.reason="reconstruction_failed";return {};}
            const Model& m=row.bank[k];
            for(int i=0;i<int(p.vars[g].size());++i)answer[p.vars[g][i]]=m[i+1];
        }
        if(!toolbox::satisfied(f.cs,answer)){stats.reason="source_rejected";return {};}
        lim.check();stats.reason="model";return answer;
    } catch(const Stop&){stats.reason="limit";return {};}
}
} // namespace core_separator
