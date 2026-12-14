// Integer radix-2 DFT, positive exponent, no normalization. The input packs
// six real strain fields into three complex transforms. Bounds in DERIVATION.md.
#include <cstdint>
#include <vector>
#include <algorithm>
#include <cstdlib>
using I=int64_t;
struct C {I r,i;};
constexpr int N=128, M=N*N*N;
constexpr I T=1<<20;
static inline C prod(C a,C b){
    return {(a.r*b.r-a.i*b.i)>>20,(a.r*b.i+a.i*b.r)>>20};
}
extern "C" int cube(const I* modes,int n,const I* trig,I* result){
    static_assert((-1LL>>1)==-1 && sizeof(C)==16);
    if(n>4096||n<1)return 1;
    C tw[N];
    for(int i=0;i<N;i++){
        tw[i]={trig[i],trig[(32-i+N)%N]};
        if(std::abs(tw[i].r)>T||std::abs(tw[i].i)>T)return 2;
    }
    int rev[N]={};
    for(int i=0;i<N;i++)for(int j=0;j<7;j++)rev[i]|=((i>>j)&1)<<(6-j);
    std::vector<unsigned __int128> energy(M);
    for(int f=0;f<3;f++){
        std::vector<C> a(M);
        I total=0;
        for(int j=0;j<n;j++){
            auto p=modes+9*j;
            int k=0;
            for(int t=0;t<3;t++){
                if(p[t]<=-N/2||p[t]>=N/2)return 3;
                k=k*N+rev[(p[t]+N)%N];
            }
            I u=p[3+2*f],v=p[4+2*f];
            if(u>=(1LL<<41)||u<=-(1LL<<41)||v>=(1LL<<41)||v<=-(1LL<<41))return 4;
            total+=std::abs(u)+std::abs(v);
            a[k]={u,v};
        }
        if(total>(1LL<<41))return 5;
        for(int stride=1;stride<M;stride*=N)for(int half=1;half<N;half*=2){
            int span=stride*half;
            for(int group=0;group<M;group+=span*2)for(int j=0;j<half;j++){
                C w=tw[j*(N/2/half)];
                for(int s=group+j*stride;s<group+(j+1)*stride;s++){
                    C x=a[s],y=prod(a[s+span],w);
                    a[s]={x.r+y.r,x.i+y.i};
                    a[s+span]={x.r-y.r,x.i-y.i};
                }
            }
        }
        for(int j=0;j<M;j++){
            C b=a[j];__int128 x=b.r,y=b.i;
            energy[j]+=(f==2?2:1)*x*x+(f>=1?2:1)*y*y;
        }
    }
    auto it=std::max_element(energy.begin(),energy.end());
    result[0]=I((*it)&((1ULL<<60)-1));result[1]=I(*it>>60);
    result[2]=it-energy.begin();
    return 0;
}
