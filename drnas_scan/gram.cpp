// Integer majorant for the mixed term, on q-perp. Compile without NDEBUG.
#include <iostream>
#include <array>
#include <vector>
#include <cassert>
#include <cmath>
#include <algorithm>
#ifdef NDEBUG
#error Enable assertions
#endif
using namespace std;
using Z=__int128_t;
using I=long long;
using V=array<I,3>;
using M=array<I,6>; // diagonals followed by entries 01,02,12
struct Mode {V p,a; int m;};
struct Slab { int top; vector<Mode> data; };
I dot(V a,V b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
I upRoot(Z x){
    assert(x>=0 && x<(Z(1)<<122));
    I v=(I)sqrt((long double)x);
    while(Z(v)*v<x) ++v;
    while(v>0 && Z(v-1)*(v-1)>=x)--v;
    return v;
}
struct Gram {
    M g={};I t=0;
    void append(M h,I r){
        t+=r;
        for(int i=0;i<6;i++)g[i]+=h[i];
    }
    I bound(V q,I n)const{
        if(!t)return 0;
        for(I x:g)assert(abs(x)<100000000000000LL);
        Z a=g[0],b=g[1],c=g[2],d=g[3],e=g[4],f=g[5],x=q[0],y=q[1],z=q[2];
        Z tr=n*(a+b+c)-(x*x*a+y*y*b+z*z*c+2*(x*y*d+x*z*e+y*z*f));
        Z det=x*x*(b*c-f*f)+y*y*(a*c-e*e)+z*z*(a*b-d*d)
             +2*(x*y*(e*f-c*d)+x*z*(d*f-b*e)+y*z*(d*e-a*f));
        Z disc=tr*tr-4*n*det;
        assert(disc>=0 && tr>=0);
        I lam=(I)((tr+upRoot(disc)+2*n-1)/(2*n));
        return (lam+t+1)/2;
    }
};
pair<I,I> solve(const vector<Mode>& A,V q,int n) {
    Gram all,part;
    int last=-1;I separate=0;
    for(const Mode& mode:A){
        if(mode.m!=last){
            separate+=part.bound(q,n); part=Gram{}; last=mode.m;
        }
        V a=mode.a,k=mode.p;
        for(int i=0;i<3;i++)k[i]+=q[i];
        I h=dot(k,k);
        if(h==0)continue;
        I s=dot(k,a),b=dot(a,a);
        // H/h^2 is the Gram matrix on q-perp.
        Z H[6]; int pos=0;
        for(int i=0;i<3;i++)H[pos++]=n*(Z(s)*s*h+2*Z(s)*h*k[i]*a[i]+(Z(b)*h-4*Z(s)*s)*k[i]*k[i]);
        for(int i=0;i<3;i++)for(int j=i+1;j<3;j++)
            H[pos++]=n*(Z(s)*h*(k[i]*a[j]+k[j]*a[i])+(Z(b)*h-4*Z(s)*s)*k[i]*k[j]);
        Z tr=(H[0]+H[1]+H[2])*n-(H[0]*q[0]*q[0]+H[1]*q[1]*q[1]+H[2]*q[2]*q[2]+2*(H[3]*q[0]*q[1]+H[4]*q[0]*q[2]+H[5]*q[1]*q[2]));
        assert(tr>=0);
        if(!tr)continue;
        // Positive integer chosen by a checked integer square root.
        I t=1+upRoot(max(tr/(2*n*h*h),Z(b)*n/10000));
        assert(t>0 && t<100000000000LL);
        I den=h*h*t;
        M g;
        for(int i=0;i<6;i++){
            Z v=H[i]/den;
            assert(v>-10000000000000LL && v<10000000000000LL);
            g[i]=(I)v+(i<3?3:0); // entrywise truncation error <1, spectral error <=3
        }
        all.append(g,t);part.append(g,t);
    }
    separate+=part.bound(q,n);
    I joint=all.bound(q,n);
    assert(joint<=separate);
    return {joint,separate};
}
int main(){
    int count;cin>>count;assert(cin && count>0 && count<=2000);
    vector<Slab> slabs(count);
    for(auto& sl:slabs){
        int n;cin>>sl.top>>n;assert(cin && sl.top>0 && sl.top<=144 && n>0 && n<=400);
        for(int i=0;i<n;i++){
            V p,a;cin>>p[0]>>p[1]>>p[2]>>a[0]>>a[1]>>a[2];
            assert(cin);
            for(I t:p)assert(abs(t)<=10);
            for(I t:a)assert(abs(t)<=1000000000LL);
            if(!dot(a,a))continue;
            sl.data.push_back({p,a,(int)dot(p,p)});
            for(I& x:p)x=-x;
            sl.data.push_back({p,a,(int)dot(p,p)}); // odd partner, overall sign irrelevant
        }
        stable_sort(sl.data.begin(),sl.data.end(),[](Mode a,Mode b){return a.m<b.m;});
    }
    vector<vector<pair<I,I>>> result(count);
    #pragma omp parallel for schedule(dynamic)
    for(int i=0;i<count;i++){
        auto& sl=slabs[i];result[i].resize(sl.top,{-1,-1});
        for(int x=0;x<12;x++)for(int y=-11;y<12;y++)for(int z=-11;z<12;z++){
            V q{x,y,z};int n=dot(q,q);
            if(n>=sl.top || q<=V{0,0,0})continue;
            auto [u,v]=solve(sl.data,q,n);
            auto& out=result[i][n];
            out.first=max(out.first,u);out.second=max(out.second,v);
        }
    }
    for(auto& row:result){
        for(auto [u,v]:row)cout<<u<<' '<<v<<' ';
        cout<<'\n';
    }
}
