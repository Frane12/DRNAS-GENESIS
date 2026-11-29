#include "exact.hpp"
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
    if(task.operation==Operation::weyl_product){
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
