// Signed 128-bit convolution for H12. All products use bounded inputs.
// 3*64*5e17*5e17 < 2^127. Every addition of products is checked.
#include <cstdint>
#include <unordered_map>
#include <array>
using Z=__int128;
using I=int64_t;
struct Mode { I k[3],v[6]; };
struct Entry { I k[3]; I pad; Z v[6]; };
static_assert(sizeof(Entry)==128 && sizeof(Mode)==72);
extern "C" int pairs(const Mode* a,int n,const Mode* b,int m,int same, Entry* out,int capacity){
    std::unordered_map<int,int> idx;
    int count=0;
    for(int i=0;i<n;++i)for(int j=same?i+1:0;j<m;++j){
        auto p=a[i].k,q=b[j].k, v=a[i].v,w=b[j].v;
        int x=p[0]+q[0], y=p[1]+q[1], z=p[2]+q[2];
        if(x<0 || (x==0 && (y<0 || (y==0 && z<=0))))continue;
        Z r=0,s=0,t=0,u=0;
        for(int d=0;d<3;d++){
            r+=Z(v[d])*q[d];s+=Z(v[d+3])*q[d];t+=Z(w[d])*p[d];u+=Z(w[d+3])*p[d];
        }
        if(!(r||s||t||u))continue;
        int key=((x+128)*257+(y+128))*257+z+128;
        auto it=idx.emplace(key,count);
        if(it.second){
            if(count>=capacity)return -1;
            out[count++]=Entry{{x,y,z},0,{}};
        }
        auto l=out[it.first->second].v;
        for(int d=0;d<3;d++){
            auto add=[](Z &val,Z arg){return __builtin_add_overflow(val,arg,&val);};
            if(add(l[d],r*w[d+3])||add(l[d],s*w[d])||add(l[d],t*v[d+3])||add(l[d],u*v[d]))return -2;
            if(add(l[d+3],-r*w[d])||add(l[d+3],s*w[d+3])||add(l[d+3],-t*v[d])||add(l[d+3],u*v[d+3]))return -2;
        }
    }
    return count;
}
