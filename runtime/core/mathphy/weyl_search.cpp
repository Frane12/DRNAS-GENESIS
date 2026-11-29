#include "exact.hpp"
#include <algorithm>

namespace mathphy {
namespace {
using ComplexPoly = std::array<Polynomial,2>;
constexpr std::size_t max_terms=4096;
void bounded_add(Polynomial& p,const Powers& e,const Rational& c){
    add_term(p,e,c);
    if(p.size()>max_terms)throw WeylLimit();
}
Polynomial derivative(const Polynomial& f,unsigned x,unsigned p,const Budget& budget){
    Polynomial out;
    for(const auto& [e,c]:f){
        budget.check();
        if(e[0]<x||e[1]<p)continue;
        Powers d=e; Rational k=c;
        for(unsigned i=0;i<x;++i)k*=d[0]--;
        for(unsigned i=0;i<p;++i)k*=d[1]--;
        bounded_add(out,d,k);
    }
    return out;
}
unsigned phase_degree(const Polynomial& p){
    unsigned d=0;for(const auto& [e,c]:p)d=std::max(d,e[0]+e[1]);return d;
}
ComplexPoly differential_star(const Polynomial& a,const Polynomial& b,const Budget& budget){
    ComplexPoly out;
    const auto nmax=std::min(phase_degree(a),phase_degree(b));
    Rational pref=1;
    for(unsigned n=0;n<=nmax;++n){
        budget.check();
        if(n)pref/=2*n;
        mpz_class binomial=1;
        for(unsigned j=0;j<=n;++j){
            const auto l=derivative(a,n-j,j,budget);
            const auto r=derivative(b,j,n-j,budget);
            Rational w=pref*binomial;
            if((j+n/2)%2)w=-w;
            for(const auto& [u,v]:l){
                budget.check();
                for(const auto& [q,k]:r){
                    budget.check();
                    Powers e{};for(unsigned i=0;i<4;++i)e[i]=u[i]+q[i];
                    e[2]+=n;bounded_add(out[n%2],e,w*v*k);
                }
            }
            if(j<n){binomial*=n-j;binomial/=j+1;}
        }
    }
    return out;
}
Json pair_json(const ComplexPoly& p){
    return {{"real",encode(p[0],4)},{"imag",encode(p[1],4)}};
}
}
Json weyl_search(const Task& task,std::string_view hash,const Budget& budget){
    Json result={{"schema",schema},{"request_sha256",hash}};
    if(task.operation==Operation::weyl_product){
        result["rule"]="weyl_product";
        result["product"]=pair_json(differential_star(task.left,task.right,budget));
    }else{
        result["rule"]="weyl_powers";
        Json powers=Json::array();
        Polynomial current=task.left;
        for(unsigned n=1;n<=task.operator_order;++n){
            budget.check();
            powers.push_back(encode(current,4));
            if(powers.dump().size()>1'500'000)throw WeylLimit();
            if(n<task.operator_order){
                auto next=differential_star(current,task.left,budget);
                require(next[1].empty(),"Power of a real Weyl Hamiltonian must be real");
                current=std::move(next[0]);
            }
        }
        result["powers"]=std::move(powers);
    }
    return result;
}
}
