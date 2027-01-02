#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <complex>
#include <vector>
#include <cstring>
#include <algorithm>
#include <chrono>
#include <fstream>
#include <string>
#include <omp.h>
extern "C" {
typedef double fftw_complex[2]; typedef struct fftw_plan_s *fftw_plan;
void *fftw_malloc(size_t); void fftw_free(void*);
int fftw_init_threads(void); void fftw_plan_with_nthreads(int);
fftw_plan fftw_plan_dft_r2c_3d(int,int,int,double*,fftw_complex*,unsigned);
fftw_plan fftw_plan_dft_c2r_3d(int,int,int,fftw_complex*,double*,unsigned);
void fftw_execute_dft_r2c(const fftw_plan,double*,fftw_complex*);
void fftw_execute_dft_c2r(const fftw_plan,fftw_complex*,double*);
void fftw_destroy_plan(fftw_plan);
}
using C=std::complex<double>; using Vec=std::vector<C>;
struct Sim{
 int N,K,TW,P,NR; size_t V,F; double nu; fftw_plan pf,pi; C*buf; double *realbuf; std::vector<double> q,inv; std::vector<int> kx,ky,kz; std::vector<unsigned char> mask;
 std::vector<double> u[3],w[3];
 Sim(int N_,double nu_,int threads):N(N_),K((N_-1)/3),TW(threads),P(N_/2+1),NR(7168),V(size_t(N)*N*N),F(size_t(N)*N*P),nu(nu_),q(F),inv(F),kx(F),ky(F),kz(F),mask(F){
 fftw_init_threads();fftw_plan_with_nthreads(TW);omp_set_num_threads(TW);
 buf=(C*)fftw_malloc(F*sizeof(C));realbuf=(double*)fftw_malloc(V*sizeof(double));pf=fftw_plan_dft_r2c_3d(N,N,N,realbuf,(fftw_complex*)buf,64);pi=fftw_plan_dft_c2r_3d(N,N,N,(fftw_complex*)buf,realbuf,64);
 for(int j=0;j<3;j++){u[j].resize(V);w[j].resize(V);}
 for(int i=0;i<N;i++)for(int j=0;j<N;j++)for(int k=0;k<P;k++){size_t z=(size_t(i)*N+j)*P+k;int x=i<=N/2?i:i-N,y=j<=N/2?j:j-N;kx[z]=x;ky[z]=y;kz[z]=k;q[z]=x*x+y*y+k*k;inv[z]=q[z]>0?1/q[z]:0;mask[z]=std::max({std::abs(x),std::abs(y),k})<=K;}
 }
 void inverse(const C*a,double*out){memcpy(buf,a,F*sizeof(C));fftw_execute_dft_c2r(pi,(fftw_complex*)buf,realbuf);memcpy(out,realbuf,V*sizeof(double));}
 void forward(const double*a,C*out){memcpy(realbuf,a,V*sizeof(double));fftw_execute_dft_r2c(pf,realbuf,(fftw_complex*)buf);double z=1./V;
 #pragma omp parallel for schedule(static)
 for(size_t i=0;i<F;i++)out[i]=mask[i]?z*buf[i]:C(0);}
 void project(Vec&a){
 #pragma omp parallel for schedule(static)
 for(size_t i=0;i<F;i++){C v=(double(kx[i])*a[i]+double(ky[i])*a[F+i]+double(kz[i])*a[2*F+i])*inv[i];if(mask[i]){a[i]-=double(kx[i])*v;a[F+i]-=double(ky[i])*v;a[2*F+i]-=double(kz[i])*v;}else a[i]=a[F+i]=a[2*F+i]=0.;}}
 void init(Vec&a){
 FILE*f=fopen("ic.bin","rb");double r[9];while(fread(r,sizeof(double),9,f)==9){int i=(int)r[0],j=(int)r[1],k=(int)r[2];if(std::max({abs(i),abs(j),abs(k)})>K)continue;size_t z=(size_t((i+N)%N)*N+(j+N)%N)*P+k;for(int l=0;l<3;l++)a[l*F+z]=C(r[3+l],r[6+l]);}fclose(f);project(a);}
 template<int M> static void stencil(double x,int N,int *idx,double*weights){double s=x*(N/(2*M_PI));s-=N*floor(s/N);int i=floor(s);double t=s-i;const int L=M/2-1;
 for(int k=0;k<M;k++){int j=k-L;idx[k]=(i+j+N)%N;double h=1.;for(int l=0;l<M;l++)if(l!=k)h*=(t-(l-L))/double(k-l);weights[k]=h;}}
 template<int M> void interpolate(const std::vector<double>&x,std::vector<double>&v,size_t begin,size_t end){
 #pragma omp parallel for schedule(static)
 for(size_t p=begin;p<end;p++){
  int ix[M],iy[M],iz[M];double wx[M],wy[M],wz[M];stencil<M>(x[3*p],N,ix,wx);stencil<M>(x[3*p+1],N,iy,wy);stencil<M>(x[3*p+2],N,iz,wz);double vx=0.,vy=0.,vz=0.;
  for(int i=0;i<M;i++)for(int j=0;j<M;j++){double qx=0,qy=0,qz=0;size_t base=(size_t(ix[i])*N+iy[j])*N;for(int k=0;k<M;k++){size_t z=base+iz[k];qx+=wz[k]*u[0][z];qy+=wz[k]*u[1][z];qz+=wz[k]*u[2][z];}double c=wx[i]*wy[j];vx+=c*qx;vy+=c*qy;vz+=c*qz;}
  v[3*p]=vx;v[3*p+1]=vy;v[3*p+2]=vz;
 }}
 void rhs(const Vec&a,Vec&r,const std::vector<double>&x,std::vector<double>&dx){
 for(int c=0;c<3;c++)inverse(a.data()+c*F,u[c].data());
 if(x.size()) {interpolate<8>(x,dx,0,x.size()/3<NR?x.size()/3:NR); if(x.size()/3>NR)interpolate<10>(x,dx,NR,x.size()/3);}
 for(int c=0;c<3;c++){
 #pragma omp parallel for schedule(static)
 for(size_t i=0;i<F;i++){
  double k1=c==0?ky[i]:c==1?kz[i]:kx[i],k2=c==0?kz[i]:c==1?kx[i]:ky[i];int j=(c+1)%3,k=(c+2)%3;buf[i]=C(0,1)*(k1*a[k*F+i]-k2*a[j*F+i]);}
 fftw_execute_dft_c2r(pi,(fftw_complex*)buf,realbuf);memcpy(w[c].data(),realbuf,V*sizeof(double));}
 #pragma omp parallel for schedule(static)
 for(size_t i=0;i<V;i++){double x=u[1][i]*w[2][i]-u[2][i]*w[1][i],y=u[2][i]*w[0][i]-u[0][i]*w[2][i],z=u[0][i]*w[1][i]-u[1][i]*w[0][i];w[0][i]=x;w[1][i]=y;w[2][i]=z;}
 for(int c=0;c<3;c++)forward(w[c].data(),r.data()+c*F);
 project(r);
 #pragma omp parallel for schedule(static)
 for(size_t i=0;i<F;i++)for(int c=0;c<3;c++)r[c*F+i]-=nu*q[i]*a[c*F+i];
 }
 void diag(const Vec&a,double t){double E=0,Z=0,D=0,tail=0,div=0;
 #pragma omp parallel for reduction(+:E,Z,D,tail,div)
 for(size_t i=0;i<F;i++){double v=(kz[i]==0||kz[i]==N/2?1.:2.)*(std::norm(a[i])+std::norm(a[F+i])+std::norm(a[2*F+i]));E+=v;Z+=q[i]*v;D+=q[i]*q[i]*v;if(std::max({std::abs(kx[i]),std::abs(ky[i]),kz[i]})>.8*K)tail+=q[i]*q[i]*v;div+=std::norm(double(kx[i])*a[i]+double(ky[i])*a[F+i]+double(kz[i])*a[2*F+i]);}
 printf("TRACE %.12g E %.15g Z %.15g tail %.12g div %.3g\n",t,E/2,Z/2,tail/D,sqrt(div));fflush(stdout);}
 void snapshot(const Vec&a,const std::vector<double>&x,double t,const std::string&prefix){char nm[300];snprintf(nm,sizeof(nm),"%s_t%06d.bin",prefix.c_str(),int(round(t*100000)));FILE *f=fopen(nm,"wb");int n=N,m=x.size()/3;fwrite(&n,4,1,f);fwrite(&m,4,1,f);fwrite(&t,8,1,f);fwrite(a.data(),sizeof(C),3*F,f);fwrite(x.data(),8,x.size(),f);fclose(f);}
};

double zval(Sim&g,const Vec&a){double Z=0;
#pragma omp parallel for reduction(+:Z)
 for(size_t i=0;i<g.F;i++){double m=(g.kz[i]==0||g.kz[i]==g.N/2?1.:2.)*(std::norm(a[i])+std::norm(a[g.F+i])+std::norm(a[2*g.F+i]));Z+=.5*g.q[i]*m;}return Z;}
void diagnostic(Sim&g,const Vec&a,const Vec&r,double t,int event){
 int nb=1;while(pow(2.,nb-1)<sqrt(3.)*g.K)nb++;
 std::vector<double> zz(nb),ee(nb),dd(nb),rr(nb);double Z=0,E=0,Ln=0,Lc=0,R=0,Rb=0,Q=0,Qb=0,tail=0,D=0;
 for(size_t i=0;i<g.F;i++){if(!g.mask[i])continue;double h=g.kz[i]==0||g.kz[i]==g.N/2?1.:2.;double e=0,d=0;
 for(int c=0;c<3;c++){e+=std::norm(a[c*g.F+i]);d+=std::real(std::conj(a[c*g.F+i])*r[c*g.F+i]);}e*=.5*h;double z=e*g.q[i];d*=h*g.q[i];int b=0;while(g.q[i]>pow(4.,b))b++;
 E+=e;Z+=z;Ln+=b*z;Lc+=g.q[i]>0?.5*log2(g.q[i])*z:0;R+=d;Rb+=b*d;Q+=g.q[i]*z;Qb+=b*g.q[i]*z;zz[b]+=z;ee[b]+=e;dd[b]+=g.q[i]*z;rr[b]+=d;
 D+=g.q[i]*z;if(std::max({std::abs(g.kx[i]),std::abs(g.ky[i]),g.kz[i]})>.8*g.K)tail+=g.q[i]*z;}
 double L=Ln/Z,lc=Lc/Z,lp=(Rb-L*R)/Z,lv=-2*g.nu*(Qb-L*Q)/Z;
 printf("DYAD %.15g %d %.15g %.15g %.15g %.15g %.15g %.15g %.15g %.15g",t,event,E,Z,L,lc,lp,lv,2*lc+log2(E/Z),tail/D);
 for(int b=0;b<nb;b++)printf(" %.15g",zz[b]);printf("\n");fflush(stdout);
}
int main(int argc,char**argv){
 int N=atoi(argv[1]);double dt=atof(argv[2]),end=atof(argv[3]),nu=atof(argv[4]);int nt=atoi(argv[5]);std::string prefix=argv[6];
 Sim g(N,nu,nt);Vec a(3*g.F),tmp(a.size()),sum(a.size()),r(a.size()),trial(a.size());g.init(a);
 std::vector<double>x(7168*3),xt(x.size()),xs(x.size()),dx(x.size()),trialx(x.size());FILE*f=fopen("labels.bin","rb");fread(x.data(),8,7168*3,f);fclose(f);
 // Same fixed original labels; native order-8 interpolation, independent of Python cubic.
 std::vector<double>empty;
 auto advance=[&](double h,bool track){
  const auto&xp=track?x:empty;
  g.rhs(a,r,xp,dx);
  #pragma omp parallel for
  for(size_t i=0;i<a.size();i++){sum[i]=r[i];tmp[i]=a[i]+h*.5*r[i];}
  if(track)for(size_t i=0;i<x.size();i++){xs[i]=dx[i];xt[i]=x[i]+h*.5*dx[i];}
  g.rhs(tmp,r,track?xt:empty,dx);
  #pragma omp parallel for
  for(size_t i=0;i<a.size();i++){sum[i]+=2.*r[i];tmp[i]=a[i]+h*.5*r[i];}
  if(track)for(size_t i=0;i<x.size();i++){xs[i]+=2*dx[i];xt[i]=x[i]+h*.5*dx[i];}
  g.rhs(tmp,r,track?xt:empty,dx);
  #pragma omp parallel for
  for(size_t i=0;i<a.size();i++){sum[i]+=2.*r[i];tmp[i]=a[i]+h*r[i];}
  if(track)for(size_t i=0;i<x.size();i++){xs[i]+=2*dx[i];xt[i]=x[i]+h*dx[i];}
  g.rhs(tmp,r,track?xt:empty,dx);
  #pragma omp parallel for
  for(size_t i=0;i<a.size();i++)trial[i]=a[i]+h/6.*(sum[i]+r[i]);
  if(track)for(size_t i=0;i<x.size();i++)trialx[i]=x[i]+h/6.*(xs[i]+dx[i]);
 };
 double t=0,next=.025,target=2*zval(g,a);int event=0;
 auto sample=[&](int e,bool snap){g.rhs(a,r,empty,dx);diagnostic(g,a,r,t,e);if(snap)g.snapshot(a,x,t,prefix);};
 sample(0,true);
 auto start=std::chrono::steady_clock::now();
 while(t<end-1e-12&&event<2){
  double h=std::min({dt,end-t,next-t});if(h<1e-12){next+=.025;continue;}
  advance(h,true);double z=zval(g,trial);int ev=0;
  if(z>=target){
   double lo=0,hi=h,zl=zval(g,a),zh=z;for(int it=0;it<10;it++){
    double m=lo+(hi-lo)*(target-zl)/(zh-zl);m=std::min(hi-.001*(hi-lo),std::max(lo+.001*(hi-lo),m));advance(m,false);double zm=zval(g,trial);
    if(std::abs(zm-target)<1e-9){hi=m;break;}
    if(zm<target){lo=m;zl=zm;}else{hi=m;zh=zm;}
   }
   h=hi;advance(h,true);event++;ev=event;target*=2;
  }
  a.swap(trial);x.swap(trialx);t+=h;
  bool regular=t>=next-1e-10;
  if(ev||regular){bool snap=ev||std::abs(t-.325)<1e-8||std::abs(t-.475)<1e-8;sample(ev,snap);fprintf(stderr,"elapsed %.1f s\n",std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count());}
  if(regular)next+=.025;
 }
 printf("COMPLETE %d %.15g %d %.15g\n",N,dt,event,t);fflush(stdout);
}
