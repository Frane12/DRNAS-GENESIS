#include <boost/multiprecision/cpp_int.hpp>
#include <array>
#include <map>
#include <tuple>
#include <iostream>
#include <stdexcept>
#include <string>
#include <regex>
using Q=boost::multiprecision::cpp_rational;
using I=boost::multiprecision::cpp_int;
using K=std::array<long long,3>;
using V=std::array<Q,3>;
using Key=std::tuple<K,long long,int,int>;
using Field=std::map<Key,V>;
constexpr size_t MAX_TERMS=20000, MAX_PAIRS=1000000;
I integer(const std::string& s) {
    if(s.empty() || s.size()>4096) throw std::runtime_error("integer bound");
    size_t p=(s[0]=='-'||s[0]=='+'); bool neg=s[0]=='-'; I v=0;
    if(p==s.size()) throw std::runtime_error("integer");
    for(;p<s.size();++p){if(s[p]<'0'||s[p]>'9')throw std::runtime_error("integer");v=v*10+(s[p]-'0');}
    return neg ? -v : v;
}
Q rational(const std::string& s){
    auto p=s.find('/');if(p==std::string::npos)return Q(integer(s));
    I d=integer(s.substr(p+1));if(d<=0)throw std::runtime_error("denominator");
    return Q(integer(s.substr(0,p)))/Q(d);
}
long long norm2(const K& k){return k[0]*k[0]+k[1]*k[1]+k[2]*k[2];}
Q dot(const V& v,const K& k){Q x=0;for(int i=0;i<3;++i)x+=v[i]*k[i];return x;}
void add(Field& f,const Key& key,const V& v,const Q& a){
    if(!a)return;
    auto& w=f[key];for(int i=0;i<3;++i)w[i]+=a*v[i];
    if(f.size()>MAX_TERMS)throw std::runtime_error("term budget");
}
void clean(Field& f){for(auto i=f.begin();i!=f.end();){const auto& v=i->second;if(v[0]==0&&v[1]==0&&v[2]==0)i=f.erase(i);else ++i;}}
Field read_field(){
    size_t n;if(!(std::cin>>n)||n>MAX_TERMS)throw std::runtime_error("field size");
    Field f;
    for(size_t j=0;j<n;++j){
        K k;long long r;int h,p;V v;std::string s;
        if(!(std::cin>>k[0]>>k[1]>>k[2]>>r>>h>>p))throw std::runtime_error("key");
        for(auto x:k)if(x < -1000000 || x > 1000000)throw std::runtime_error("wave bound");
        if(norm2(k)==0||r<1||r>10000000000000LL||h<0||h>64||p<0||p>1)throw std::runtime_error("key bound");
        for(auto& x:v){if(!(std::cin>>s))throw std::runtime_error("coefficient");x=rational(s);}
        if(!f.emplace(Key{k,r,h,p},v).second)throw std::runtime_error("duplicate key");
    }
    clean(f);return f;
}
Field nonlinear(const Field& l,const Field& r){
    if(l.size()*r.size()>MAX_PAIRS)throw std::runtime_error("pair budget");
    Field out;
    for(const auto& [a,u]:l)for(const auto& [b,v]:r){
        const auto& [p,m,h,i]=a;const auto& [q,n,g,j]=b;
        Q x=dot(u,q);if(x==0)continue;
        K k{p[0]+q[0],p[1]+q[1],p[2]+q[2]};if(norm2(k)==0)continue;
        int phase=(i+j+3)%4;
        add(out,Key{k,m+n,h+g,phase%2},v,phase>=2?-x:x);
    }
    for(auto& [key,v]:out){const auto& k=std::get<0>(key);Q c=dot(v,k)/norm2(k);for(int i=0;i<3;++i)v[i]-=c*k[i];}
    clean(out);return out;
}
Field heat(const Field& f){
    Field out;
    for(const auto& [key,v]:f){const auto& [k,r,h,p]=key;
        add(out,key,v,Q(norm2(k)-r));if(h)add(out,Key{k,r,h-1,p},v,Q(h));}
    clean(out);return out;
}
Field duhamel(const Field& f){
    Field out;
    for(const auto& [key,v]:f){const auto& [k,r,h,p]=key;auto natural=norm2(k),delta=natural-r;
        if(!delta){add(out,Key{k,natural,h+1,p},v,Q(1)/Q(h+1));continue;}
        Q c=Q(1)/Q(delta);
        for(int j=h;j>=0;--j){add(out,Key{k,r,j,p},v,c);if(j)c*=Q(-j)/Q(delta);}
        add(out,Key{k,natural,0,p},v,-c);
    }
    clean(out);return out;
}
int main(){
    try{
        std::string version,op;if(!(std::cin>>version>>op)||version!="DRNAS-FOURIER-1")throw std::runtime_error("protocol");
        auto a=read_field();Field result;
        if(op=="nonlinear"){auto b=read_field();result=nonlinear(a,b);}
        else if(op=="heat")result=heat(a);
        else if(op=="duhamel")result=duhamel(a);
        else throw std::runtime_error("unsupported operation");
        std::string trailing;if(std::cin>>trailing)throw std::runtime_error("trailing input");
        std::cout<<"DRNAS-FOURIER-1 OK "<<result.size()<<'\n';
        for(const auto& [key,v]:result){const auto& [k,r,h,p]=key;
            std::cout<<k[0]<<' '<<k[1]<<' '<<k[2]<<' '<<r<<' '<<h<<' '<<p;
            for(const auto& x:v)std::cout<<' '<<x;std::cout<<'\n';}
        return 0;
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 2;}
}
