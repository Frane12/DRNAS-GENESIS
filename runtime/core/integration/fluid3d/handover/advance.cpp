// Fast path for worst3d.rk. Same compact modes, curl, Leray projector and CFL.
// Public FFTW3 C ABI. Compiled in the run directory, never in the evidence tree.
#include <algorithm>
#include <cmath>
#include <complex>
#include <vector>
#include <omp.h>
using C = std::complex<double>;
using Field = std::vector<C>;
using Vec = std::vector<double>;
extern "C" {
    struct fftw_plan_s;
    using Plan = fftw_plan_s *;
    Plan fftw_plan_dft_c2r_3d(int,int,int,C*,double*,unsigned);
    Plan fftw_plan_dft_r2c_3d(int,int,int,double*,C*,unsigned);
    void fftw_execute_dft_c2r(Plan,C*,double*);
    void fftw_execute_dft_r2c(Plan,double*,C*);
    void fftw_destroy_plan(Plan);
}
struct Mode {int index,x,y,z; double a,b,c,q,inv;};
inline C I(C u){return {-u.imag(),u.real()};}
inline void project(C& u,C& v,C& w,const Mode& k){
    C d=(u*k.a+v*k.b+w*k.c)*k.inv;
    u-=k.a*d;v-=k.b*d;w-=k.c*d;
}

struct Box {
    int n,K,H,L,M;
    double lens,nu;
    std::vector<Mode> modes;
    std::vector<Vec> p;
    std::vector<Field> freq;
    Plan backward, forward;
    Box(int N,double ell,double visc):n(N),K((N-1)/3),H(N*N*(N/2+1)),L(N*N*N),
        M((2*K+1)*(2*K+1)*(K+1)),lens(ell),nu(visc),p(7,Vec(L)),freq(7,Field(H)){
        for(int i=0;i<=2*K;i++) for(int j=0;j<=2*K;j++) for(int z=0;z<=K;z++){
            int x=i>K?i-2*K-1:i, y=j>K?j-2*K-1:j;
            int idx=(((x+n)%n)*n+(y+n)%n)*(n/2+1)+z;
            double q=ell*ell*(x*x+y*y+z*z);
            modes.push_back({idx,x,y,z,x*ell,y*ell,z*ell,q,q==0?0:1/q});
        }
        backward=fftw_plan_dft_c2r_3d(n,n,n,freq[0].data(),p[0].data(),64);
        forward=fftw_plan_dft_r2c_3d(n,n,n,p[0].data(),freq[0].data(),64);
    }
    ~Box(){fftw_destroy_plan(backward);fftw_destroy_plan(forward);}

    // Exact trigonometric evaluation for the distinguished particle.
    void marker(const C *a,const double *x,double *v){
        Field phase[3];
        for(int d=0;d<3;d++){
            phase[d].resize(2*K+1);
            for(int j=-K;j<=K;j++) phase[d][j+K]=std::polar(1.,x[d]*lens*j);
        }
        double b=0,c=0,d=0;
        #pragma omp parallel for reduction(+:b,c,d)
        for(int j=0;j<M;j++){
            auto k=modes[j];
            C z=phase[0][K+k.x]*phase[1][K+k.y]*phase[2][K+k.z]*(k.z?2.:1.);
            b+=(a[j]*z).real();c+=(a[M+j]*z).real();d+=(a[2*M+j]*z).real();
        }
        v[0]=b;v[1]=c;v[2]=d;
    }
    // Independent particle cloud, tensor-product six-point interpolation.
    void cloud(const double *x,double *v,int count){
        #pragma omp parallel for
        for(int r=1;r<count;r++){
            int index[3][6];double w[3][6];
            for(int d=0;d<3;d++){
                double t=x[3*r+d]*lens*n/(2*M_PI);
                int start=int(std::floor(t))-2;
                for(int i=0;i<6;i++){
                    index[d][i]=((start+i)%n+n)%n;
                    double z=1;
                    for(int j=0;j<6;j++) if(i!=j) z*=(t-start-j)/(i-j);
                    w[d][i]=z;
                }
            }
            double a=0,b=0,c=0;
            for(int i=0;i<6;i++) for(int j=0;j<6;j++){
                int m=(index[0][i]*n+index[1][j])*n;
                double z=w[0][i]*w[1][j];
                for(int k=0;k<6;k++){
                    double y=z*w[2][k];int l=m+index[2][k];
                    a+=p[0][l]*y;b+=p[1][l]*y;c+=p[2][l]*y;
                }
            }
            v[3*r]=a;v[3*r+1]=b;v[3*r+2]=c;
        }
    }
    // One passive scalar. Conservative derivative -div M(u f) at every stage.
    double rhs(const C* a,C* out,const double *x,double *v,int count,double *cost,bool speed){
        #pragma omp parallel for
        for(int d=0;d<7;d++) std::fill(freq[d].begin(),freq[d].end(),0.);
        #pragma omp parallel for
        for(int j=0;j<M;j++){
            const Mode &k=modes[j];int l=k.index;
            C u=a[j],b=a[M+j],w=a[2*M+j];
            freq[0][l]=u;freq[1][l]=b;freq[2][l]=w;
            freq[3][l]=I(k.b*w-k.c*b);freq[4][l]=I(k.c*u-k.a*w);freq[5][l]=I(k.a*b-k.b*u);
            freq[6][l]=a[3*M+j];
        }
        #pragma omp parallel for
        for(int d=0;d<7;d++) fftw_execute_dft_c2r(backward,freq[d].data(),p[d].data());
        marker(a,x,v);cloud(x,v,count);
        double vmax=0;
        #pragma omp parallel for reduction(max:vmax)
        for(int j=0;j<L;j++){
            double u=p[0][j],b=p[1][j],w=p[2][j],r=p[3][j],s=p[4][j],t=p[5][j],f=p[6][j];
            if(speed) vmax=std::max(vmax,std::abs(u)+std::abs(b)+std::abs(w));
            p[0][j]=b*t-w*s;p[1][j]=w*r-u*t;p[2][j]=u*s-b*r;
            p[3][j]=u*f;p[4][j]=b*f;p[5][j]=w*f;
        }
        #pragma omp parallel for
        for(int d=0;d<6;d++) fftw_execute_dft_r2c(forward,p[d].data(),freq[d].data());
        double Z=0,P=0,D=0,scale=1./L;
        #pragma omp parallel for reduction(+:Z,P,D)
        for(int j=0;j<M;j++){
            auto &k=modes[j];int l=k.index;
            C u=freq[0][l]*scale,b=freq[1][l]*scale,w=freq[2][l]*scale;
            project(u,b,w,k);
            double c=k.q*(k.z?2.:1.);
            double z=c*(std::norm(a[j])+std::norm(a[M+j])+std::norm(a[2*M+j]));
            Z+=z/2;D+=nu*k.q*z;
            P+=c*(u*std::conj(a[j])+b*std::conj(a[M+j])+w*std::conj(a[2*M+j])).real();
            out[j]=u-nu*k.q*a[j];out[M+j]=b-nu*k.q*a[M+j];out[2*M+j]=w-nu*k.q*a[2*M+j];
            out[3*M+j]=-I(k.a*freq[3][l]+k.b*freq[4][l]+k.c*freq[5][l])*scale;
        }
        cost[0]=Z;cost[1]=P;cost[2]=D;
        return vmax*K*lens;
    }
    int advance(C *a,double *x,int count,double interval,double dt,double cfl,double *ledger){
        int steps=0;double t=0, price[3],h=0;
        Field b(4*M),r(4*M),sum(4*M);
        Vec y(3*count),v(3*count),total(3*count);
        while(t<interval-1e-12){
            if(++steps>100000) return -1;
            for(int j=0;j<4;j++){
                double speed=rhs(j?b.data():a,r.data(),j?y.data():x,v.data(),count,price,j==0);
                if(j==0) h=std::min({interval-t,dt,cfl/std::max(speed,1e-12),.2/(nu*K*K*lens*lens)});
                if(!(h>1.e-13 && std::isfinite(price[0]+price[1]+price[2]))) return -1;
                double m=(j==0||j==3)?1.:2.,delta=(j<2?h/2:h);
                for(int l=0;l<3;l++) ledger[l]+=m*h*price[l]/6;
                #pragma omp parallel for
                for(int l=0;l<4*M;l++){
                    sum[l]=j?sum[l]+m*r[l]:r[l];
                    if(j==3) a[l]+=h/6*sum[l];
                    else b[l]=a[l]+delta*r[l];
                }
                for(int l=0;l<3*count;l++){
                    total[l]=j?total[l]+m*v[l]:v[l];
                    if(j==3) x[l]+=h/6*total[l];
                    else y[l]=x[l]+delta*v[l];
                }
            }
            #pragma omp parallel for
            for(int l=0;l<M;l++) project(a[l],a[l+M],a[l+2*M],modes[l]);
            t+=h;
        }
        return steps;
    }
};
extern "C" Box* create_grid(int n,double lens,double nu,int threads){
    omp_set_num_threads(threads);
    return new Box(n,lens,nu);
}
extern "C" void drop_grid(Box *b){delete b;}
extern "C" int advance(Box* b,C *u,double *x,int count,double h,double step,double cfl,double *cost){
    return b->advance(u,x,count,h,step,cfl,cost);
}
