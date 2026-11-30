// Exact signed Fourier convolution of a cubic time-polynomial reference.
// All arithmetic before the final squared norm sum is bounded signed int128.
#include <array>
#include <vector>
#include <iostream>
#include <stdexcept>
#include <cstdint>
#include <iomanip>
using I=__int128_t;
using U=__uint128_t;
using V=std::array<I,3>;
using K3=std::array<int,3>;
I ab(I x){return x<0?-x:x;}
// 320-bit unsigned accumulation with checked carries.
// Each exact residual numerator is <2^120. Squaring, weighting and summing
// all modes therefore fit easily; carries are checked even beyond this bound.
struct Wide {
    std::array<uint64_t,5> limb{};
    void add64(uint64_t x,unsigned i){
        while(x){
            if(i>=limb.size())throw std::runtime_error("wide overflow");
            U a=U(limb[i])+x;
            limb[i++]=(uint64_t)a;
            x=(uint64_t)(a>>64);
        }
    }
    void add128(U x,unsigned i){
        add64((uint64_t)x,i);
        add64((uint64_t)(x>>64),i+1);
    }
    void weighted_square(I a,unsigned weight){
        if(a<0)throw std::runtime_error("negative square input");
        U z=(U)a;
        uint64_t d[2]={(uint64_t)z,(uint64_t)(z>>64)};
        for(unsigned i=0;i<2;i++)for(unsigned j=0;j<2;j++){
            U p=U(d[i])*d[j];
            add128(U((uint64_t)p)*weight,i+j);
            add128(U((uint64_t)(p>>64))*weight,i+j+1);
        }
    }
    void print()const{
        std::cout<<std::hex<<std::setfill('0');
        for(int i=4;i>=0;i--)std::cout<<std::setw(16)<<limb[i];
        std::cout<<std::dec<<"\n";
    }
};
struct Mode{K3 k;V c;};
int main(){
  try{
    int K,H,lambda;
    if(!(std::cin>>K>>H>>lambda)||K<1||K>12||H<1||H>16384||lambda<0||lambda>64)throw std::runtime_error("range");
    const I Q=I(1)<<40, cap=I(1)<<50;
    int M=2*K+1,L=4*K+1,sz=L*L*L;
    auto ix=[L,K](int a,int b,int c){return ((a+2*K)*L+b+2*K)*L+c+2*K;};
    auto small=[M,K](int a,int b,int c){return ((a+K)*M+b+K)*M+c+K;};
    std::array<std::vector<V>,4> coeff;
    std::array<std::vector<Mode>,4> active;
    I total=0;
    for(int j=0;j<4;j++){
      coeff[j].resize(M*M*M);
      for(int a=-K;a<=K;a++)for(int b=-K;b<=K;b++)for(int c=-K;c<=K;c++){
        V v{};
        for(int z=0;z<3;z++){long long x;if(!(std::cin>>x))throw std::runtime_error("input");v[z]=I(x);total+=ab(v[z]);if(total>cap)throw std::runtime_error("integer envelope");}
        if(I(a)*v[0]+I(b)*v[1]+I(c)*v[2]!=0)throw std::runtime_error("not solenoidal");
        if(a==0&&b==0&&c==0&&v!=V{})throw std::runtime_error("nonzero mean");
        coeff[j][small(a,b,c)]=v;
        if(v!=V{})active[j].push_back({{a,b,c},v});
      }
      for(auto &m:active[j]){
        auto t=coeff[j][small(-m.k[0],-m.k[1],-m.k[2])];
        for(int z=0;z<3;z++)if(t[z]!=-m.c[z])throw std::runtime_error("not real odd field");
      }
    }
    // ||c||_1 summed over time degrees <=2^50.
    // |n|<=12*2^100; projected numerator and linear terms <2^120.
    // Thus all int128 operations below are exact, with considerable margin.
    std::array<std::vector<V>,7> n;
    for(auto &a:n)a.resize(sz);
    for(int j=0;j<4;j++)for(int l=0;l<4;l++)
      for(auto &p:active[j])for(auto &q:active[l]){
        I d=p.c[0]*q.k[0]+p.c[1]*q.k[1]+p.c[2]*q.k[2];
        if(!d)continue;
        auto &v=n[j+l][ix(p.k[0]+q.k[0],p.k[1]+q.k[1],p.k[2]+q.k[2])];
        for(int z=0;z<3;z++)v[z]+=d*q.c[z];
      }
    for(int j=0;j<7;j++){
      Wide sum, sum0, sum1;
      for(int a=-2*K;a<=2*K;a++)for(int b=-2*K;b<=2*K;b++)for(int c=-2*K;c<=2*K;c++){
        int kk=a*a+b*b+c*c;
        V v=n[j][ix(a,b,c)];
        if(!kk){if(v!=V{})throw std::runtime_error("mean residual");continue;}
        K3 k={a,b,c};
        I kd=I(a)*v[0]+I(b)*v[1]+I(c)*v[2];
        bool inside=std::abs(a)<=K&&std::abs(b)<=K&&std::abs(c)<=K;
        for(int z=0;z<3;z++){
          I lin=0;
          if(inside&&j<4)lin+=I(kk)*coeff[j][small(a,b,c)][z]*Q;
          if(inside&&j<3)lin+=I(j+1)*H*coeff[j+1][small(a,b,c)][z]*Q;
          // Q^2 * R = lin - n + k(k.n)/|k|^2.
          I numerator=I(kk)*(lin-v[z])+I(k[z])*kd;
          I outward=(ab(numerator)+kk-1)/kk;
          sum.weighted_square(outward,unsigned(kk+lambda));
          sum0.weighted_square(outward,1);
          sum1.weighted_square(outward,unsigned(kk));
        }
      }
      sum.print();
      sum0.print();
      sum1.print();
    }
  }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
}
