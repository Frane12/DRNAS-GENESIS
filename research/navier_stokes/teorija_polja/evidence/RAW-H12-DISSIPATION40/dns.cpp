// Independent numerical check of the entire H12 window. Not interval arithmetic.
// g++ -O3 -std=c++17 dns.cpp -l:libfftw3.so.3 -o dns
#include <complex>
#include <vector>
#include <array>
#include <iostream>
#include <algorithm>
#include <cassert>
#include <cmath>
using namespace std;
using C=complex<double>; using Vec=array<C,3>; using V=vector<Vec>;
extern "C" {
  void* fftw_plan_dft_c2r_3d(int,int,int,C*,double*,unsigned);
  void* fftw_plan_dft_r2c_3d(int,int,int,double*,C*,unsigned);
  void fftw_execute(void*);
  void fftw_destroy_plan(void*);
}
struct Mode {int id,x,y,z; double d,mul,wt[2];};
int main(int argc,char** argv){
    assert(argc==3);
    int n=stoi(argv[1]),steps=stoi(argv[2]),L=n*n*n,H=n*n*(n/2+1);
    assert(n%2==0 && n>=24 && steps>0);
    vector<Mode> q; V u;
    double nu=0.005,dt=50./9/steps;
    for(int x=-(n-1)/3;x<=(n-1)/3;x++)for(int y=-(n-1)/3;y<=(n-1)/3;y++)for(int z=0;z<=(n-1)/3;z++){
        int id=(((x+n)%n*n+(y+n)%n)*(n/2+1)+z);
        double d=x*x+y*y+z*z;
        if(!d)continue;
        double ramp=clamp((d-36)/108.,0.,1.);
        q.push_back({id,x,y,z,d,z?2.:1.,{ramp-(d>=9)/16.,ramp-clamp((d-9)/27.,0.,1.)/16}});
    }
    int N=q.size();u.resize(N);
    int x,y,z,filled=0;
    while(cin>>x>>y>>z){
        Vec v{};
        for(int i=0;i<3;i++){double a,b;cin>>a>>b;v[i]=C(a,b);}
        if(z<0)continue;
        for(int i=0;i<N;i++)if(x==q[i].x && y==q[i].y && z==q[i].z){u[i]=v;filled++;}
    }
    assert(filled==6);
    vector<C> tmp(H);
    vector<double> r(L),v[3],w[3];
    for(int j=0;j<3;j++){v[j].resize(L);w[j].resize(L);}
    auto inv=fftw_plan_dft_c2r_3d(n,n,n,tmp.data(),r.data(),64);
    auto fw=fftw_plan_dft_r2c_3d(n,n,n,r.data(),tmp.data(),64);
    assert(inv&&fw);
    V omega(N),a(N),b(N),c(N),d(N),mid(N);
    auto rhs=[&](const V& f,V& out){
        for(int i=0;i<N;i++){
            const auto &p=q[i];const auto &U=f[i];
            omega[i]={C(0,p.y)*U[2]-C(0,p.z)*U[1],C(0,p.z)*U[0]-C(0,p.x)*U[2],C(0,p.x)*U[1]-C(0,p.y)*U[0]};
        }
        for(int j=0;j<3;j++){
            fill(tmp.begin(),tmp.end(),0.);
            for(int i=0;i<N;i++)tmp[q[i].id]=f[i][j];
            fftw_execute(inv);copy(r.begin(),r.end(),v[j].begin());
            fill(tmp.begin(),tmp.end(),0.);
            for(int i=0;i<N;i++)tmp[q[i].id]=omega[i][j];
            fftw_execute(inv);copy(r.begin(),r.end(),w[j].begin());
        }
        for(int j=0;j<3;j++){
            int t=(j+1)%3,l=(j+2)%3;
            for(int i=0;i<L;i++)r[i]=v[t][i]*w[l][i]-v[l][i]*w[t][i];
            fftw_execute(fw);
            for(int i=0;i<N;i++)out[i][j]=tmp[q[i].id]/double(L);
        }
        for(int i=0;i<N;i++){
            auto &o=out[i];const auto &p=q[i];
            C dot=(o[0]*double(p.x)+o[1]*double(p.y)+o[2]*double(p.z))/p.d;
            o[0]-=dot*double(p.x);o[1]-=dot*double(p.y);o[2]-=dot*double(p.z);
            for(int j=0;j<3;j++)o[j]-=nu*p.d*f[i][j];
        }
    };
    auto combine=[&](V& k,double h){
        for(int i=0;i<N;i++)for(int j=0;j<3;j++)mid[i][j]=u[i][j]+h*k[i][j];
    };
    cout.precision(17);
    cout<<"step,t,E,Z,P,nuJ,Zdot,rho,rhodot,Edot_error,divergence,tailZ,sharp,soft\n";
    for(int t=0;t<=steps;t++){
        rhs(u,a);
        long double E=0,Z=0,J=0,P=0,Zd=0,Ed=0,div=0,tail=0,W[2]={};
        for(int i=0;i<N;i++){
            const auto &p=q[i];
            div+=p.mul*norm(u[i][0]*double(p.x)+u[i][1]*double(p.y)+u[i][2]*double(p.z));
            for(int j=0;j<3;j++){
                double e=p.mul*norm(u[i][j])/2,dot=p.mul*real(conj(u[i][j])*a[i][j]);
                E+=e;Z+=p.d*e;J+=2*p.d*p.d*e;Zd+=dot*p.d;Ed+=dot;
                P+=p.mul*p.d*real(conj(u[i][j])*(a[i][j]+nu*p.d*u[i][j]));
                if(4*max({abs(p.x),abs(p.y),abs(p.z)})>=n)tail+=p.d*e;
                for(int l=0;l<2;l++)W[l]+=p.wt[l]*(dot+31./32*nu*36*e);
            }
        }
        assert(isfinite(E) && E>0 && abs(Ed+2*nu*Z)<1e-10 && abs(P-nu*J-Zd)<1e-10);
        cout<<t<<','<<t*dt<<','<<E<<','<<Z<<','<<P<<','<<nu*J<<','<<Zd<<','<<Z/E<<','<<(Zd*E-Z*Ed)/(E*E)<<','<<Ed+2*nu*Z<<','<<sqrt(div)<<','<<tail/Z<<','<<W[0]<<','<<W[1]<<'\n';
        if(t==steps)break;
        combine(a,dt/2);rhs(mid,b);combine(b,dt/2);rhs(mid,c);combine(c,dt);rhs(mid,d);
        for(int i=0;i<N;i++)for(int j=0;j<3;j++)u[i][j]+=(a[i][j]+2.*(b[i][j]+c[i][j])+d[i][j])*(dt/6);
    }
    fftw_destroy_plan(inv);fftw_destroy_plan(fw);
}
