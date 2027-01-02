#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
using u32=uint32_t;using u64=uint64_t;using i64=int64_t;using i128=__int128_t;
struct C{ i64 r=0,i=0;};
struct V{C x[3];};
struct WC{i128 r=0,i=0;}; struct WV{WC x[3];};
using WideField=vector<vector<WV>>;
C add(C a,C b){return {a.r+b.r,a.i+b.i};}
C sub(C a,C b){return {a.r-b.r,a.i-b.i};}
C mult(C a,C b){return {a.r*b.r-a.i*b.i,a.r*b.i+a.i*b.r};}
C sc(C a,i64 b){return {a.r*b,a.i*b};}
C cj(C a){return {a.r,-a.i};}
C it(C a){return {-a.i,a.r};}
V cross(V a,V b){V o;for(int j=0;j<3;j++)o.x[j]=sub(mult(a.x[(j+1)%3],b.x[(j+2)%3]),mult(a.x[(j+2)%3],b.x[(j+1)%3]));return o;}
string dec(i128 x){if(!x)return "0";bool neg=x<0;if(neg)x=-x;string s;while(x){s.push_back('0'+int(x%10));x/=10;}if(neg)s+='-';reverse(s.begin(),s.end());return s;}
static int N,K,T;static size_t M;
inline size_t ix(int x,int y,int z){return (size_t((x+N)%N)*N+(y+N)%N)*N+(z+N)%N;}
i64 l1(V a){i64 s=0;for(auto v:a.x)s+=llabs(v.r)+llabs(v.i);return s;}
i64 iabs(i64 a){return a<0?-a:a;}
bool prime(u32 p){if(p<2)return false;for(u32 d=2;u64(d)*d<=p;d++)if(p%d==0)return false;return true;}
u64 powm(u64 a,u64 b,u64 p){u64 r=1;while(b){if(b&1)r=r*a%p;a=a*a%p;b>>=1;}return r;}
bool rootok(u32 p,u32 g){if(!prime(p))return false;u32 n=p-1;for(u32 d=2;u64(d)*d<=n;d++)if(n%d==0){if(powm(g,(p-1)/d,p)==1)return false;while(n%d==0)n/=d;}return n==1||powm(g,(p-1)/n,p)!=1;}
template<u32 P> inline u32 mul(u32 a,u32 b){return u64(a)*b%P;}
template<u32 P> inline u32 plusm(u32 a,u32 b){u32 s=a+b;return s>=P?s-P:s;}
template<u32 P> inline u32 minusm(u32 a,u32 b){return a>=b?a-b:a+P-b;}
template<u32 P> inline u32 mod(i64 x){i64 a=x%P;return a<0?a+P:a;}
template<u32 P> struct NTT{
 vector<int> rev;vector<vector<u32>> rt[2];u32 inN;
 NTT(){int bits=__builtin_ctz(N);rev.resize(N);for(int i=1;i<N;i++)rev[i]=(rev[i>>1]>>1)|((i&1)<<(bits-1));for(int inv=0;inv<2;inv++)for(int len=2;len<=N;len*=2){u32 root=powm(3,(P-1)/len,P);if(inv)root=powm(root,P-2,P);vector<u32> v(len/2);v[0]=1;for(int j=1;j<len/2;j++)v[j]=mul<P>(v[j-1],root);rt[inv].push_back(move(v));}inN=powm(N,P-2,P);}
 inline void line(u32* a,bool inv){for(int i=0;i<N;i++)if(i<rev[i])swap(a[i],a[rev[i]]);int s=0;for(int len=2;len<=N;len*=2,s++){int h=len/2;auto &r=rt[inv][s];for(int i=0;i<N;i+=len)for(int j=0;j<h;j++){u32 u=a[i+j],v=mul<P>(a[i+j+h],r[j]);a[i+j]=plusm<P>(u,v);a[i+j+h]=minusm<P>(u,v);}}if(inv)for(int i=0;i<N;i++)a[i]=mul<P>(a[i],inN);}
 void transform(vector<u32>&a,bool inv){
 #pragma omp parallel for schedule(static)
 for(int q=0;q<N*N;q++)line(a.data()+size_t(q)*N,inv);
 #pragma omp parallel
 {vector<u32>b(N);
 #pragma omp for schedule(static)
 for(int q=0;q<N*N;q++){int x=q/N,z=q%N;size_t p=size_t(x)*N*N+z;for(int y=0;y<N;y++)b[y]=a[p+size_t(y)*N];line(b.data(),inv);for(int y=0;y<N;y++)a[p+size_t(y)*N]=b[y];}
 #pragma omp for schedule(static)
 for(int q=0;q<N*N;q++){int y=q/N,z=q%N;size_t p=size_t(y)*N+z;for(int x=0;x<N;x++)b[x]=a[p+size_t(x)*N*N];line(b.data(),inv);for(int x=0;x<N;x++)a[p+size_t(x)*N*N]=b[x];}}
 }
};
using Field=vector<vector<V>>;using Arr=vector<u32>;using Poly=vector<Arr>;
template<u32 P> Poly embedding(NTT<P>&ntt,const Field&U,const Field&W,bool neg){
 u32 im=powm(3,(P-1)/4,P);if(neg)im=P-im;
 Poly f(3*T,Arr(M)),g(3*T,Arr(M));
 for(int d=0;d<T;d++)for(int j=0;j<3;j++){
 auto &a=f[d*3+j],&b=g[d*3+j];
 #pragma omp parallel for
 for(size_t p=0;p<M;p++){C t=U[d][p].x[j],s=W[d][p].x[j];a[p]=plusm<P>(mod<P>(t.r),mul<P>(im,mod<P>(t.i)));b[p]=plusm<P>(mod<P>(s.r),mul<P>(im,mod<P>(s.i)));}
 ntt.transform(a,false);ntt.transform(b,false);
 }
 Poly out(3*(2*T-1),Arr(M));
 for(int l=0;l<2*T-1;l++)for(int j=0;j<3;j++){
 int b=(j+1)%3,c=(j+2)%3;auto &a=out[3*l+j];
 #pragma omp parallel for
 for(size_t p=0;p<M;p++){
   u32 v=0;for(int i=max(0,l-T+1);i<=min(T-1,l);i++){int k=l-i;
    v=plusm<P>(v,minusm<P>(mul<P>(f[3*i+b][p],g[3*k+c][p]),mul<P>(f[3*i+c][p],g[3*k+b][p])));}
   a[p]=v;
 } ntt.transform(a,true);
 }
 return out;
}
template<u32 P> pair<Poly,Poly> conv(const Field&U,const Field&W){
 NTT<P> ntt; auto a=embedding<P>(ntt,U,W,false),b=embedding<P>(ntt,U,W,true);
 u32 half=(P+1)/2,im=powm(3,(P-1)/4,P),inv2i=mul<P>(half,powm(im,P-2,P));
 for(int d=0;d<(int)a.size();d++){
 #pragma omp parallel for
 for(size_t p=0;p<M;p++){u32 plus=a[d][p],minus=b[d][p];a[d][p]=mul<P>(half,plusm<P>(plus,minus));b[d][p]=mul<P>(inv2i,minusm<P>(plus,minus));}
 }return {move(a),move(b)};
}
i64 recover(u32 a,u32 b,u32 p,u32 q,u32 inv){i64 d=(i64(b)-a)%q;if(d<0)d+=q;u64 t=u64(d)*inv%q;u64 s=a+u64(p)*t,m=u64(p)*q;return s>m/2?i64(s)-i64(m):i64(s);}
WideField reconstruct(const pair<Poly,Poly>&a,const pair<Poly,Poly>*b,const pair<Poly,Poly>*c,i128 bound){
 constexpr u32 p=998244353,q=1004535809,r=469762049;u32 iq=powm(p,q-2,q);i128 m=i128(p)*q;u32 ir=powm(u64(m%r),r-2,r);
 WideField out(2*T-1,vector<WV>(M));int err=0;
 for(int l=0;l<2*T-1;l++){
 #pragma omp parallel for reduction(+:err)
 for(size_t i=0;i<M;i++)for(int j=0;j<3;j++){int d=3*l+j;
 auto cv=[&](u32 x,u32 y,u32 z)->i128{
 if(!b)return x>p/2?i128(x)-p:i128(x);
 i64 delta=(i64(y)-x)%q;if(delta<0)delta+=q;i128 v=i128(x)+i128(p)*(u64(delta)*iq%q);
 if(!c)return v>m/2?v-m:v;
 i64 dz=(i64(z)-i64(v%r))%r;if(dz<0)dz+=r;
 v+=m*(u64(dz)*ir%r);i128 mm=m*r;return v>mm/2?v-mm:v;
 };
 i128 re=cv(a.first[d][i],b?b->first[d][i]:0,c?c->first[d][i]:0),im=cv(a.second[d][i],b?b->second[d][i]:0,c?c->second[d][i]:0);
 if(re>bound||re< -bound||im>bound||im< -bound){err++;continue;}
 out[l][i].x[j]={re,im};}}
 if(err)throw runtime_error("UNKNOWN CRT or output range violation");return out;
}
int runmain(int argc,char**argv){
 static_assert(sizeof(V)==48); static_assert(__BYTE_ORDER__==__ORDER_LITTLE_ENDIAN__);
 if(argc<4)throw runtime_error("usage: K T threads [dense|heat|file] [output|-] [amp] [input|-] [max_primes]");
 K=atoi(argv[1]);T=atoi(argv[2]);int threads=atoi(argv[3]); string mode=argc>4?argv[4]:"dense", file=argc>5?argv[5]:"-";int amp=argc>6?atoi(argv[6]):1000;
 if(K<1||K>63||T<1||T>4||amp<0||amp>1000000|| (K>31&&T>1)){cout<<"UNKNOWN resource or coefficient limit\n";return 4;} N=1;while(N<4*K+1)N*=2;M=size_t(N)*N*N;omp_set_num_threads(threads);
 if(!rootok(998244353,3)||!rootok(1004535809,3)||!rootok(469762049,3)||((998244353-1)%N)||((1004535809-1)%N)||((469762049-1)%N)){cout<<"UNKNOWN prime/root/length\n";return 2;}
 auto start=chrono::steady_clock::now();Field U(T,vector<V>(M)),W(T,vector<V>(M));
 int B=24;if(mode=="file"){if(argc<8)throw runtime_error("missing finite input file");ifstream f(argv[7],ios::binary);int hdr[4];f.read((char*)hdr,sizeof(hdr));if(!f||hdr[0]!=K||hdr[1]!=T||hdr[2]<1||hdr[2]>36||hdr[3]!=N)throw runtime_error("input header mismatch");B=hdr[2];}
 i64 Den=1LL<<B;
 mt19937 gen(7419);uniform_int_distribution<int>d(-amp,amp);
 if(mode=="file"){
 if(argc<8)throw runtime_error("missing finite input file");
 ifstream f(argv[7],ios::binary);int hdr[4];f.read((char*)hdr,sizeof(hdr));if(!f||hdr[0]!=K||hdr[1]!=T||hdr[2]!=B||hdr[3]!=N)throw runtime_error("input header mismatch");
 for(int j=0;j<T;j++)for(int x=-K;x<=K;x++)for(int y=-K;y<=K;y++)for(int z=-K;z<=K;z++){
   auto &v=U[j][ix(x,y,z)];f.read((char*)&v,sizeof(V));if(!f)throw runtime_error("truncated input");
   for(auto a:v.x)if(a.r<-1000000000000LL||a.r>1000000000000LL||a.i<-1000000000000LL||a.i>1000000000000LL)throw runtime_error("input coefficient exceeds overflow guard");
 }
 if(f.peek()!=EOF)throw runtime_error("trailing input bytes");
 for(int j=0;j<T;j++)for(int x=-K;x<=K;x++)for(int y=-K;y<=K;y++)for(int z=-K;z<=K;z++){auto a=U[j][ix(x,y,z)],b=U[j][ix(-x,-y,-z)];for(int c=0;c<3;c++)if(a.x[c].r!=b.x[c].r||a.x[c].i!=-b.x[c].i)throw runtime_error("input Hermitian mismatch");}
 }else if(mode=="heat"){
  // rational dyadic small-amplitude degree-3 Taylor approximation of heat evolution at nu=1/8,h=1/8.
  // U=(0, (1/128) cos x,0); mode amplitude 1/256; all coeffs rounded using exact integer arithmetic.
  i64 co[4]={Den/256,-Den/(256*64),Den/(256*8192),-i64((Den+3LL*256*64*64*64)/(6LL*256*64*64*64))};
  for(int j=0;j<T;j++){U[j][ix(1,0,0)].x[1]={co[j],0};U[j][ix(-1,0,0)].x[1]={co[j],0};}
 }else for(int j=0;j<T;j++)for(int x=-K;x<=K;x++)for(int y=-K;y<=K;y++)for(int z=-K;z<=K;z++){
 if(!(x>0||(x==0&&y>0)||(x==0&&y==0&&z>0)))continue;
 V A;for(auto &a:A.x)a={d(gen),d(gen)};V k{{{x,0},{y,0},{z,0}}};
 V v=cross(k,A);for(int i=0;i<3;i++){v.x[i]=it(v.x[i]);U[j][ix(x,y,z)].x[i]=v.x[i];U[j][ix(-x,-y,-z)].x[i]=cj(v.x[i]);}
 }
 i128 total=0,maxW=0;long long nonzero=0;
 for(int j=0;j<T;j++)for(int x=-K;x<=K;x++)for(int y=-K;y<=K;y++)for(int z=-K;z<=K;z++){
 size_t p=ix(x,y,z);V v=U[j][p],k{{{x,0},{y,0},{z,0}}};if(x==0&&y==0&&z==0&&l1(v)!=0)throw runtime_error("mean must vanish");C div=add(add(sc(v.x[0],x),sc(v.x[1],y)),sc(v.x[2],z));if(div.r||div.i)throw runtime_error("div");V w=cross(k,v);for(int i=0;i<3;i++)w.x[i]=it(w.x[i]);W[j][p]=w;total+=l1(v);maxW=max(maxW,i128(l1(w)));nonzero+=l1(v)>0;
 }
 i128 bound=total*maxW;const i128 modulus2=i128(998244353)*1004535809,modulus=modulus2*469762049;
 int maxpr=argc>8?atoi(argv[8]):3;if(maxpr<1||maxpr>3)throw runtime_error("invalid modulus budget");i128 available=maxpr==1?i128(998244353):maxpr==2?modulus2:modulus;
 if(2*bound>=available || (bound && total>((i128(1)<<126)-1)/bound)){cout<<"{\"status\":\"UNKNOWN_CRT_RANGE\",\"bound\":\""<<dec(bound)<<"\",\"available_modulus\":\""<<dec(available)<<"\"}"<<endl;return 3;}
 auto P1=conv<998244353>(U,W);bool two=2*bound>=998244353,three=2*bound>=modulus2;WideField out;
 if(two){auto P2=conv<1004535809>(U,W);if(three){auto P3=conv<469762049>(U,W);out=reconstruct(P1,&P2,&P3,bound);}else out=reconstruct(P1,&P2,nullptr,bound);}else out=reconstruct(P1,nullptr,nullptr,bound);
 P1={};
 // Exact direct convolution at all modes of small test, 24 deterministic modes of larger test.
 int checked=0;mt19937 rng(1246);uniform_int_distribution<int> kd(-2*K,2*K);
 auto check=[&](int x,int y,int z){
 for(int l=0;l<2*T-1;l++){
 i128 re[3]={},im[3]={};
 for(int j=max(0,l-T+1);j<=min(l,T-1);j++)for(int px=max(-K,x-K);px<=min(K,x+K);px++)for(int py=max(-K,y-K);py<=min(K,y+K);py++)for(int pz=max(-K,z-K);pz<=min(K,z+K);pz++){
 V a=U[j][ix(px,py,pz)],b=W[l-j][ix(x-px,y-py,z-pz)];for(int c=0;c<3;c++){int i=(c+1)%3,k=(c+2)%3;C u=a.x[i],v=b.x[k],w=a.x[k],z=b.x[i];re[c]+=i128(u.r)*v.r-i128(u.i)*v.i-i128(w.r)*z.r+i128(w.i)*z.i;im[c]+=i128(u.r)*v.i+i128(u.i)*v.r-i128(w.r)*z.i-i128(w.i)*z.r;}}
 auto v=out[l][ix(x,y,z)];for(int c=0;c<3;c++)if(re[c]!=v.x[c].r||im[c]!=v.x[c].i)throw runtime_error("direct mismatch");}checked++;
 };
 if(K<=2){for(int x=-2*K;x<=2*K;x++)for(int y=-2*K;y<=2*K;y++)for(int z=-2*K;z<=2*K;z++)check(x,y,z);}else{for(int j=0;j<24;j++)check(kd(rng),kd(rng),kd(rng));check(0,0,0);check(1,2,3);}
 vector<i128>power(3*T-2);for(int j=0;j<T;j++)for(int l=0;l<2*T-1;l++)for(int x=-K;x<=K;x++)for(int y=-K;y<=K;y++)for(int z=-K;z<=K;z++){
 size_t p=ix(x,y,z);for(int c=0;c<3;c++){C u=U[j][p].x[c]; WC v=out[l][p].x[c];power[j+l]+=i128(u.r)*v.r+i128(u.i)*v.i;}
 }
 for(auto p:power)if(p)throw runtime_error("nonzero exact polynomial energy");
 // Verify every output support and Hermitian coefficient in exact integer arithmetic.
 i128 maxout=0;for(auto &f:out)for(int x=0;x<N;x++)for(int y=0;y<N;y++)for(int z=0;z<N;z++){
 int X=x<=N/2?x:x-N,Y=y<=N/2?y:y-N,Z=z<=N/2?z:z-N;auto a=f[ix(x,y,z)],b=f[ix(-x,-y,-z)];if(max({abs(X),abs(Y),abs(Z)})>2*K&&any_of(begin(a.x),end(a.x),[](WC a){return a.r!=0||a.i!=0;}))throw runtime_error("outside convolution support");
 for(int c=0;c<3;c++){if(a.x[c].r!=b.x[c].r||a.x[c].i!=-b.x[c].i)throw runtime_error("Hermitian");maxout=max({maxout,(a.x[c].r<0?-a.x[c].r:a.x[c].r),(a.x[c].i<0?-a.x[c].i:a.x[c].i)});}
 }
 if(file!="-"){ofstream f(file,ios::binary);int hdr[4]={K,T,B,N};f.write((char*)hdr,sizeof(hdr));for(auto&j:U)for(int x=-K;x<=K;x++)for(int y=-K;y<=K;y++)for(int z=-K;z<=K;z++)f.write((char*)&j[ix(x,y,z)],sizeof(V));for(auto&j:out)for(int x=-2*K;x<=2*K;x++)for(int y=-2*K;y<=2*K;y++)for(int z=-2*K;z<=2*K;z++){auto v=j[ix(x,y,z)];for(auto a:v.x)for(i128 n:{a.r,a.i}){__uint128_t v=static_cast<__uint128_t>(n);u64 words[2]={u64(v),u64(v>>64)};f.write((char*)words,16);}}if(!f)throw runtime_error("output write failed");}
 auto sec=chrono::duration<double>(chrono::steady_clock::now()-start).count();
 cout<<"{\"status\":\"PASS\",\"K\":"<<K<<",\"N\":"<<N<<",\"time_coefficients\":"<<T<<",\"nonzero_input_modes_across_time\":"<<nonzero<<",\"bound\":\""<<dec(bound)<<"\",\"crt_modulus\":\""<<dec(three?modulus:two?modulus2:i128(998244353))<<"\",\"primes\":"<<(three?3:two?2:1)<<",\"max_integer_coefficient\":"<<dec(maxout)<<",\"output_bits\":128,\"direct_modes\":"<<checked<<",\"exact_energy_polynomial_zero\":true,\"seconds\":"<<sec<<"}"<<endl;return 0;
}
int main(int argc,char**argv){try{return runmain(argc,argv);}catch(const exception&e){cout<<"{\"status\":\"UNKNOWN_OR_INVALID\",\"reason\":\""<<e.what()<<"\"}"<<endl;return 4;}}
