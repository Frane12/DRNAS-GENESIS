#pragma once
#include "vendor/unified/formula.hpp"
#include <array>
#include <bit>
#include <cmath>
#include <map>
#include <numeric>
#include <utility>

// A SAT-only candidate builder. Beliefs are hints. All search steps after
// projection preserve the full extracted affine system, and the original CNF
// is the sole acceptance test. Failure never produces an UNSAT assertion.
namespace core_dense {
using namespace std;
using toolbox::Input;
using toolbox::Model;
using toolbox::Time;
using V=vector<int>;
using Key=array<int,3>;
struct Limit{};
struct Guard {
    Time end;
    void check() const { if(toolbox::Clock::now()>=end)throw Limit{}; }
};
struct Stats {
    int parity=0,rank=0,free_bits=-1,ordinary=0,rounds=0,raw_bad=-1,projected_bad=-1,best=-1;
    int max_support=0,windows=0,commits=0,max_window=0;
    long long entries=0,states=0;
    string result="idle";
};
struct Factor {
    Key l;
    int kind; // 0 = disjunction, 1 = XOR RHS 1, 2 = XOR RHS 0
    double message[3]={};
};
struct Equation{ V variables; int bit=0; };
struct System {
    vector<Factor> factors;
    vector<Key> clauses;
    vector<Equation> rows;
};
inline System extract(const Input& f,Guard clock){
    map<Key,unsigned> patterns;
    int work=0;
    for(const V& c:f.cs){
        if((++work&511)==0)clock.check();
        if(c.size()!=3)return {};
        int a=abs(c[0]),b=abs(c[1]),d=abs(c[2]);
        if(!(a<b&&b<d))return {};
        patterns[{a,b,d}]|=1u<<((c[0]<0)*4+(c[1]<0)*2+(c[2]<0));
    }
    System sys;
    for(auto [t,mask]:patterns){
        if((++work&511)==0)clock.check();
        for(unsigned half:{0x69u,0x96u})if((mask&half)==half){
            int rhs=half==0x69u;
            sys.factors.push_back({t,rhs?1:2});
            sys.rows.push_back({V(t.begin(),t.end()),rhs});
            mask^=half;
        }
        for(int i=0;i<8;++i)if((mask>>i)&1){
            auto c=t;
            for(int j=0;j<3;++j)if(i&(4>>j))c[j]*=-1;
            sys.factors.push_back({c,0});sys.clauses.push_back(c);
        }
    }
    return sys;
}
inline int violations(const Input& f,const Model& m){
    int bad=0;
    for(auto& c:f.cs)bad+=!any_of(c.begin(),c.end(),[&](int l){return m[abs(l)]==(l>0);});
    return bad;
}
// Damped cavity log odds. Each parity check replaces exactly its four
// forbidden sign patterns; any other clauses on the triple remain active.
inline vector<double> infer(const Input& f,System& s,Guard clock,Stats& st){
    vector<double> total(f.n+1),next(f.n+1),best(f.n+1);
    st.raw_bad=int(f.cs.size())+1;
    Model m(f.n+1);
    for(int it=1;it<=120;++it){
        clock.check();fill(next.begin(),next.end(),0.);
        int work=0;
        for(auto& g:s.factors){
            if((++work&1023)==0)clock.check();
            double q[3];
            for(int j=0;j<3;++j){
                int l=g.l[j];
                double w=(total[abs(l)]-g.message[j])*(l>0?1:-1);
                q[j]=1./(1.+exp(clamp(w,-24.,24.)));
            }
            for(int j=0;j<3;++j){
                int l=g.l[j];
                double a=q[(j+1)%3],b=q[(j+2)%3],w;
                if(g.kind){
                    double x=(1.-2*a)*(1.-2*b);
                    w=log((1.+x)/(1.-x))*(g.kind==1?1:-1);
                }else w=-log(1.-a*b)*(l>0?1:-1);
                g.message[j]=.4*g.message[j]+.6*w;
                next[abs(l)]+=g.message[j];
            }
        }
        ++st.rounds;total.swap(next);
        if(it%4)continue;
        for(int v=1;v<=f.n;++v)m[v]=total[v]>0;
        int n=violations(f,m);
        if(n<=st.raw_bad){best=total;st.raw_bad=n;}
        if(!n)break;
    }
    return best;
}
inline V combine(const V& a,const V& b){
    V z;z.reserve(a.size()+b.size());
    set_symmetric_difference(a.begin(),a.end(),b.begin(),b.end(),back_inserter(z));
    return z;
}
struct Projection {
    Model value;
    vector<V> support;
    V free;
};
// Choose less certain pivots first. Each x is a constant plus an XOR of
// free coordinates. Forward substitution is exact for any values of the free bits.
inline Projection reduce(int n,const System& s,const vector<double>& score,Guard clock,Stats& st){
    V perm(n),pos(n+1);iota(perm.begin(),perm.end(),1);
    sort(perm.begin(),perm.end(),[&](int a,int b){
        return make_pair(abs(score[a]),a)>make_pair(abs(score[b]),b);
    });
    for(int i=0;i<n;++i)pos[perm[i]]=i;
    vector<Equation> basis(n);long long work=0;
    for(auto a:s.rows){
        clock.check();
        for(int& v:a.variables)v=pos[v];
        sort(a.variables.begin(),a.variables.end());
        while(!a.variables.empty()){
            int k=a.variables.back();auto& row=basis[k];
            if(row.variables.empty())break;
            if((work+=a.variables.size()+row.variables.size())>30000000)throw Limit{};
            a.variables=combine(a.variables,row.variables);a.bit^=row.bit;
            if(a.variables.size()>4096)throw Limit{};
            clock.check();
        }
        if(a.variables.empty()){
            if(a.bit){st.result="parity_conflict_unproved";return {};}
        }else{
            int pivot=a.variables.back();
            basis[pivot]=move(a);++st.rank;
        }
    }
    st.free_bits=n-st.rank;
    Projection p;p.value.resize(n+1);p.support.resize(n+1);
    for(int i=0;i<n;++i){
        clock.check();
        int v=perm[i];auto& row=basis[i];auto& vars=p.support[v];
        if(row.variables.empty()){
            vars.push_back(v);p.free.push_back(v);p.value[v]=score[v]>0;
        }else{
            p.value[v]=row.bit;
            for(int j:row.variables)if(j!=i){
                int u=perm[j];p.value[v]^=p.value[u];
                if((work+=vars.size()+p.support[u].size())>50000000)throw Limit{};
                vars=combine(vars,p.support[u]);
                if(vars.size()>4096)throw Limit{};
            }
        }
        st.max_support=max(st.max_support,int(vars.size()));
        if((st.entries+=vars.size())>3000000)throw Limit{};
    }
    return p;
}
inline bool holds(const Key& c,const Model& m){
    return m[abs(c[0])]==(c[0]>0)||m[abs(c[1])]==(c[1]>0)||m[abs(c[2])]==(c[2]>0);
}
// A 64-bit truth vector for all choices of six low-order bits.
inline uint64_t parity_lanes(unsigned mask){
    const uint64_t bits[]={0xaaaaaaaaaaaaaaaaULL,0xccccccccccccccccULL,
        0xf0f0f0f0f0f0f0f0ULL,0xff00ff00ff00ff00ULL,0xffff0000ffff0000ULL,0xffffffff00000000ULL};
    uint64_t t=0;
    for(int k=0;k<6;++k)if(mask&(1u<<k))t^=bits[k];
    return t;
}
// Only the selected free bits can change. Preserve *all* currently satisfied
// clauses and satisfy the selected one. Other violations can be fixed later.
inline bool repair(const Input& f,const System& s,const vector<double>& b,Projection& p,
                   Guard clock,Stats& st){
    auto& m=p.value;int n=f.n;
    vector<V> scopes(s.clauses.size()),occ(n+1);
    long long count=0;
    for(int i=0;i<int(s.clauses.size());++i){
        if((i&127)==0)clock.check();
        V& q=scopes[i];
        for(int l:s.clauses[i]){
            const auto& dep=p.support[abs(l)];
            q.insert(q.end(),dep.begin(),dep.end());
        }
        sort(q.begin(),q.end());q.erase(unique(q.begin(),q.end()),q.end());
        if((count+=q.size())>5000000)throw Limit{};
        for(int x:q)occ[x].push_back(i);
    }
    V member(n+1),seen(n+1);
    int epoch=0;
    for(int pass=0;pass<6;++pass){
        int changed=0;
        for(int seed=0;seed<int(s.clauses.size());++seed){
            if((seed&63)==0)clock.check();
            if(holds(s.clauses[seed],m))continue;
            for(int width:{6,10,15}){
                if(st.windows>=256||st.states>=3000000)return false;
                ++epoch;V block;
                auto add=[&](int v){if(seen[v]!=epoch){seen[v]=epoch;block.push_back(v);}};
                auto cost=[&](int x,int y){
                    return make_pair(abs(b[x]),x)<make_pair(abs(b[y]),y);
                };
                for(int v:scopes[seed])add(v);
                sort(block.begin(),block.end(),cost);
                if(block.empty())break;
                if(int(block.size())>width)block.resize(width);
                size_t start=0;
                for(int k=0;k<3&&int(block.size())<width;++k){
                    size_t end=block.size();if(end==start)break;
                    for(size_t j=start;j<end;++j){
                        clock.check();
                        for(int i:occ[block[j]])for(int v:scopes[i])add(v);
                    }
                    sort(block.begin()+end,block.end(),cost);start=end;
                    if(int(block.size())>width)block.resize(width);
                }
                V affected{seed};
                for(int j=0;j<int(block.size());++j){
                    member[block[j]]=1<<j;
                    for(int i:occ[block[j]])if(holds(s.clauses[i],m))affected.push_back(i);
                }
                sort(affected.begin()+1,affected.end());
                affected.erase(unique(affected.begin()+1,affected.end()),affected.end());
                struct Bit{unsigned mask;uint64_t low;};
                vector<array<Bit,3>> table;
                for(int i:affected){
                    if((table.size()&255)==0)clock.check();
                    array<Bit,3> term{};
                    for(int j=0;j<3;++j){
                        int l=s.clauses[i][j];unsigned z=0;
                        for(int v:p.support[abs(l)])z^=unsigned(member[v]);
                        term[j]={z,parity_lanes(z)^(m[abs(l)]==(l>0)?~uint64_t(0):0)};
                    }
                    table.push_back(term);
                }
                ++st.windows;st.max_window=max(st.max_window,int(block.size()));
                unsigned states=1u<<block.size(),choice=0;
                int weight=100;
                for(unsigned top=0;top<states;top+=64){
                    clock.check();st.states+=min(64u,states-top);
                    uint64_t good=states>=64?~uint64_t(0):(uint64_t(1)<<states)-1;
                    for(const auto& term:table){
                        uint64_t row=0;
                        for(auto bit:term)row|=bit.low^(popcount(top&bit.mask)%2?~uint64_t(0):0);
                        good&=row;
                        if(!good)break;
                    }
                    while(good){
                        unsigned z=top+countr_zero(good);good&=good-1;
                        if(popcount(z)<weight){weight=popcount(z);choice=z;}
                    }
                    if(weight==1)break;
                }
                if(choice){
                    for(int v=1;v<=n;++v){
                        unsigned z=0;for(int u:p.support[v])z^=unsigned(member[u]);
                        m[v]^=popcount(z&choice)%2;
                    }
                    ++st.commits;++changed;
                }
                for(int v:block)member[v]=0;
                if(choice||int(block.size())<width)break;
            }
        }
        st.best=violations(f,m);
        if(st.best==0)return true;
        if(!changed)break;
    }
    return false;
}
inline Model solve(const Input& f,Time until,Stats& st){
    Guard clock{until};
    try{
        if(f.n<3||f.n>40000||f.cs.size()>240000){st.result="size";return {};}
        System sys=extract(f,clock);st.parity=int(sys.rows.size());st.ordinary=int(sys.clauses.size());
        if(!st.parity){st.result="unsupported";return {};}
        vector<double> score=infer(f,sys,clock,st);
        auto p=reduce(f.n,sys,score,clock,st);
        if(p.value.empty())return {};
        st.projected_bad=st.best=violations(f,p.value);
        if(!st.best)st.result="affine";
        else if(st.best<=max(32,f.n/30)&&repair(f,sys,score,p,clock,st))st.result="symbolic";
        else {st.result="open";return {};}
        clock.check();
        if(toolbox::satisfied(f.cs,p.value))return p.value;
        st.result="source_rejected";return {};
    }catch(const Limit&){st.result="limit";return {};}
}
} // namespace core_dense
