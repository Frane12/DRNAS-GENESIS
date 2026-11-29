#include "exact.hpp"
#include "weyl_basis.hpp"
#include <algorithm>

namespace mathphy {
namespace {
using ComplexPoly=std::array<Polynomial,2>;
// Independent monomial contraction: never invokes the differential generator.
mpz_class falling(unsigned n,unsigned k){
    mpz_class v=1;for(unsigned i=0;i<k;++i)v*=n-i;return v;
}
mpz_class factorial(unsigned n){
    mpz_class v=1;for(unsigned i=2;i<=n;++i)v*=i;return v;
}
ComplexPoly contract(const Polynomial& a,const Polynomial& b,const Budget& budget){
    ComplexPoly out;
    for(const auto& [u,cu]:a){
        budget.check();
        for(const auto& [v,cv]:b){
            budget.check();
            for(unsigned j=0;j<=std::min(u[0],v[1]);++j)
                for(unsigned k=0;k<=std::min(u[1],v[0]);++k){
                    budget.check();
                    const unsigned n=j+k;
                    Powers e{u[0]+v[0]-n,u[1]+v[1]-n,u[2]+v[2]+n,u[3]+v[3]};
                    mpz_class num=falling(u[0],j)*falling(v[1],j)*falling(u[1],k)*falling(v[0],k);
                    mpz_class den=factorial(j)*factorial(k);den<<=n;
                    Rational weight(num,den);weight.canonicalize();
                    if((k+n/2)%2)weight=-weight;
                    add_term(out[n%2],e,cu*cv*weight);
                    if(out[n%2].size()>4096)throw WeylLimit();
                }
        }
    }
    return out;
}
// Independent sparse column elimination, not the generator's dense row RREF.
class SparseRank {
    std::map<Powers,Polynomial> pivots;
public:
    bool insert(Polynomial v,const Budget& budget){
        while(!v.empty()){
            budget.check();
            auto e=v.begin()->first;Rational c=v.begin()->second;
            auto old=pivots.find(e);
            if(old==pivots.end()){
                for(auto& [key,value]:v)value/=c;
                pivots.emplace(e,std::move(v));return true;
            }
            for(const auto& [key,value]:old->second)add_term(v,key,-c*value);
            if(v.size()>4096)throw WeylLimit();
        }
        return false;
    }
    std::size_t size()const{return pivots.size();}
};
Json audit_centralizer(const Task& task,const Json& cert,const Budget& budget){
    fields(cert,{"schema","request_sha256","rule","basis","rank","monomial_count"});
    require(cert.at("rule")=="weyl_centralizer","Wrong centralizer rule");
    const auto monomials=weyl_basis(task.search_degree);
    const auto n=monomials.size();
    require(cert.at("monomial_count").is_number_unsigned()&&cert.at("monomial_count")==n,
            "Wrong centralizer dimension");
    SparseRank image;
    for(const auto& e:monomials){
        budget.check();
        image.insert(contract(task.left,Polynomial{{e,1}},budget)[1],budget);
    }
    const auto rank=image.size();
    require(cert.at("rank").is_number_unsigned()&&cert.at("rank")==rank,"Wrong centralizer rank");
    const auto& laws=cert.at("basis");
    require(laws.is_array()&&laws.size()==n-rank,"Incomplete centralizer basis");
    SparseRank kernel;
    Json verified=Json::array();
    for(const auto& terms:laws){
        budget.check();
        auto law=parse_polynomial(terms,4,task.search_degree);
        require(!law.empty(),"Zero basis vector");
        for(const auto& [e,v]:law)require(e[0]+e[1]>0,"Central monomial in quotient basis");
        require(contract(task.left,law,budget)[1].empty(),"Nonzero commutator");
        require(kernel.insert(law,budget),"Linearly dependent centralizer basis");
        verified.push_back(encode(law,4));
    }
    return {{"claim","WEYL_CENTRALIZER_BASIS"},{"basis",std::move(verified)},
            {"dimension",kernel.size()},{"rank",rank},{"monomial_count",n},
            {"degree_bound",task.search_degree},{"commutator_residual","0"},
            {"completeness","All rational-coefficient real Weyl polynomials through the stated total degree, modulo Q[hbar,g]."}};
}
Json pair_json(const ComplexPoly& p){
    return {{"real",encode(p[0],4)},{"imag",encode(p[1],4)}};
}
}
Json weyl_audit(const Task& task,std::string_view hash,const Json& cert,const Budget& budget){
    Json scope={{"algebra","formal one-pair Weyl polynomial algebra"},
                {"variables",{"X","P","hbar","g"}},{"central_parameters",{"hbar","g"}},
                {"coefficients","Q(i)"},{"commutator_convention","[X,P]_star = i*hbar"},
                {"limitations","Formal identities only; no assertion about operator domains, spectra, analytic convergence or physical novelty."}};
    Json result={{"request_sha256",hash},{"scope",scope},{"rule",cert.at("rule")}};
    if(task.operation==Operation::weyl_centralizer){
        result.update(audit_centralizer(task,cert,budget));
        result["scope"]["coefficients"]="Q";
        result["scope"]["quotient"]="central polynomials Q[hbar,g], through the same total degree bound";
        result["scope"]["quantifier"]="formal polynomial identity for all parameter values; specializations may have additional symmetries";
    }else if(task.operation==Operation::weyl_product){
        fields(cert,{"schema","request_sha256","rule","product"});
        require(cert.at("rule")=="weyl_product","Wrong Weyl product rule");
        auto expected=pair_json(contract(task.left,task.right,budget));
        require(cert.at("product")==expected,"Weyl product certificate mismatch");
        result.update(Json{{"claim","WEYL_PRODUCT_IDENTITY"},{"product",std::move(expected)}});
    }else{
        fields(cert,{"schema","request_sha256","rule","powers"});
        require(cert.at("rule")=="weyl_powers","Wrong Weyl powers rule");
        const auto& p=cert.at("powers");
        require(p.is_array()&&p.size()==task.operator_order,"Missing or extra Weyl power");
        Polynomial current=task.left;
        Json checked=Json::array();
        for(unsigned i=0;i<task.operator_order;++i){
            budget.check();
            auto expected=encode(current,4);
            require(p[i]==expected,"Weyl power recurrence mismatch");
            checked.push_back(std::move(expected));
            // For real symbols the imaginary part is half the commutator / i.
            auto next=contract(current,task.left,budget);
            require(next[1].empty(),"Nonzero exact Weyl commutator");
            if(i+1<task.operator_order)current=std::move(next[0]);
        }
        result.update(Json{{"claim","WEYL_POWER_IDENTITIES"},{"powers",std::move(checked)},
                           {"checked_order",task.operator_order},{"commutator_residual","0"}});
    }
    budget.check();return result;
}
}
