// Sparse replay of the retained cubic only. Full residuals are always supplied separately by BLOCK43.
#include <cstdint>
#include <vector>
#include <algorithm>
#include <cassert>
using I=int64_t;
using Z=__int128;
struct Edge {int p,q,t;};
static std::vector<Edge> edges;
static std::vector<int> modes;
static int size_now;
static int id(int x,int y,int z){return ((x+128)*257+y+128)*257+z+128;}
extern "C" int prepare(const int* k,int n){
    if(n<=0||n>4096)return -1;
    modes.assign(k,k+3*n);edges.clear();size_now=n;
    std::vector<int> slots(257*257*257,-1);
    for(int i=0;i<n;++i){
        auto x=k[3*i],y=k[3*i+1],z=k[3*i+2];
        if(std::max({std::abs(x),std::abs(y),std::abs(z)})>=64)return -2;
        if(x>0||(x==0&&(y>0||(y==0&&z>0))))slots[id(x,y,z)]=i;
    }
    for(int i=0;i<n;++i)for(int j=i+1;j<n;++j){
        int l=id(k[3*i]+k[3*j],k[3*i+1]+k[3*j+1],k[3*i+2]+k[3*j+2]);
        if(slots[l]>=0)edges.push_back({i,j,slots[l]});
    }
    return edges.size();
}
extern "C" int evaluate(const I* a,const I* b,int same,Z* out,int n){
    if(n!=size_now)return -1;
    auto work=[&](int i,int j,int k){
        auto p=&modes[3*i],q=&modes[3*j];auto v=a+6*i,w=b+6*j;
        Z r=0,s=0,t=0,u=0;
        for(int d=0;d<3;d++){
            r+=Z(v[d])*q[d];s+=Z(v[d+3])*q[d];t+=Z(w[d])*p[d];u+=Z(w[d+3])*p[d];
        }
        Z* l=out+6*k;
        for(int d=0;d<3;d++){
            auto add=[](Z &val,Z arg){return __builtin_add_overflow(val,arg,&val);};
            if(add(l[d],r*w[d+3])||add(l[d],s*w[d])||add(l[d],t*v[d+3])||add(l[d],u*v[d]))return false;
            if(add(l[d+3],-r*w[d])||add(l[d+3],s*w[d+3])||add(l[d+3],-t*v[d])||add(l[d+3],u*v[d+3]))return false;
        }
        return true;
    };
    for(auto e:edges){
        if(!work(e.p,e.q,e.t))return -2;
        if(!same&&!work(e.q,e.p,e.t))return -2;
    }
    return 0;
}
