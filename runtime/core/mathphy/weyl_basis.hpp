#pragma once
#include "exact.hpp"
namespace mathphy {
// Canonical complement of the central polynomials Q[hbar,g].
inline std::vector<Powers> weyl_basis(unsigned d) {
    std::vector<Powers> out;
    for(unsigned x=0;x<=d;++x)
        for(unsigned p=0;p<=d-x;++p)
            for(unsigned h=0;h<=d-x-p;++h)
                for(unsigned g=0;g<=d-x-p-h;++g)
                    if(x+p)out.push_back({x,p,h,g});
    return out;
}
}
