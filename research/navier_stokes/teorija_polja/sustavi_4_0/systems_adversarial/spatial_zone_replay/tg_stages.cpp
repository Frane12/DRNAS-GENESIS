// DRNAS • independent Taylor-Green replay, double precision.
// Positive-face MAC grid. Odd normal and even tangential reflection across the
// three planes x_i=0,pi. DCT-II/III diagonalizes the pressure Neumann problem.
// Build: g++ -O3 -march=native -std=c++17 tg.cpp -l:libfftw3.so.3 -o tg
// Run: ./tg N substeps T < times.txt > replay.csv
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <algorithm>
#include <string>
using namespace std;
extern "C" {
void* fftw_plan_r2r_3d(int,int,int,double*,double*,int,int,int,unsigned);
void fftw_execute(void*);
void fftw_destroy_plan(void*);
}
using V=vector<double>;
int main(int argc,char**argv){
 if(argc<4) return 1;
 int N=atoi(argv[1]), sub=atoi(argv[2]), n=N/2, m=n+2, M=m*m*m, B=n*n*n;
 if(N%2||N<8||sub<=0)return 2;
 double h=acos(-1.)/n, ih=1./h, nu=0.002, T=atof(argv[3]);
 int d[3]={1,m,m*m};
 V u(3*M), a(3*M), b(3*M), g(3*M), p(B), mult(B);
 void* fw=fftw_plan_r2r_3d(n,n,n,p.data(),p.data(),5,5,5,64);
 void* bw=fftw_plan_r2r_3d(n,n,n,p.data(),p.data(),4,4,4,64);
 #define LOOP for(int z=0;z<n;z++)for(int y=0;y<n;y++)for(int x=0;x<n;x++)
 #define IDX int i=1+x+m*(1+y+m*(1+z)),j=x+n*(y+n*z)
 LOOP {
  IDX;
  double xx=h*(x+0.5),yy=h*(y+0.5),zz=h*(z+0.5);
  u[i]=x==n-1?0:sin(xx+h*0.5)*cos(yy)*cos(zz);
  u[i+M]=y==n-1?0:-cos(xx)*sin(yy+h*0.5)*cos(zz);
  double q=2*(3-cos(h*x)-cos(h*y)-cos(h*z));
  mult[j]=j==0?0:-h*h/(q*8*B);
 }
 auto bc=[&](V& v){
  for(int l=0;l<3;l++) for(int r=0;r<3;r++) {
   int s=d[r],o=d[(r+1)%3],w=d[(r+2)%3];
   for(int y=0;y<m;y++)for(int x=0;x<m;x++){
    int i=l*M+x*o+y*w;
    if(r==l){v[i]=v[i+s*n]=0;v[i+s*(n+1)]=-v[i+s*(n-1)];}
    else {v[i]=v[i+s];v[i+s*(n+1)]=v[i+s*n];}
   }
  }
 };
 puts("k,t,E,Z,P,D,Y,div_rms,N2,R2,workU_N,S3_center,p_rms");
 FILE* bands=(argc>4?fopen(argv[4],"w"):nullptr);
 if(bands)fprintf(bands,"N,sub,step96,t,k_lower,E,Z,P,D,Y\n");
 auto rhs=[&](V& v,int k,double t){
  bc(v);
  for(int l=0;l<3;l++){
   int s=d[l]; double* c=v.data()+l*M;
   LOOP {
    IDX;
    double conv=0,dif=-6*c[i];
    for(int r=0;r<3;r++){
     int e=d[r]; double* h0=v.data()+r*M+i;
     conv+=(c[i]+c[i+e])*(h0[0]+h0[s])-(c[i]+c[i-e])*(h0[-e]+h0[s-e]);
     dif+=c[i+e]+c[i-e];
    }
    g[l*M+i]=-.25*ih*conv+nu*ih*ih*dif;
   }
  }
  bc(g);
  LOOP {IDX;p[j]=ih*(g[i]-g[i-1]+g[M+i]-g[M+i-m]+g[2*M+i]-g[2*M+i-m*m]);}
  fftw_execute(fw);
  for(int j=0;j<B;j++)p[j]*=mult[j];
  fftw_execute(bw);
  LOOP {IDX;
   if(x<n-1)g[i]-=(p[j+1]-p[j])*ih;
   if(y<n-1)g[M+i]-=(p[j+n]-p[j])*ih;
   if(z<n-1)g[2*M+i]-=(p[j+n*n]-p[j])*ih;
  }
  if(k<0)return; if(k/sub<920 && k%(32*sub)!=0)return;
  #ifdef DENSE
  #include "dense.inc"
  #else
  #include "bands.inc"
  #endif
  double E=0,Z=0,D=0,Y=0,div=0,NN=0,RR=0,UN=0,S=0,pp=0;
  LOOP {IDX; double tr=0,ss=0;
   for(int l=0;l<3;l++){
    double* c=v.data()+l*M+i;
    double F=g[l*M+i],L=ih*ih*(6*c[0]-c[1]-c[-1]-c[m]-c[-m]-c[m*m]-c[-m*m]);
    E+=c[0]*c[0]; Z+=c[0]*L; D+=nu*L*L;Y+=F*L;
    double NL=F+nu*L,R=F-nu*L;
    NN+=NL*NL; RR+=R*R;UN+=c[0]*NL;
    tr+=ih*(c[0]-c[-d[l]]); double uf=(c[0]+c[-d[l]])*.5;ss+=uf*uf;
   }
   div+=tr*tr;S+=ss*sqrt(ss);pp+=p[j]*p[j];
  }
  printf("%d,%.16g,%.16g,%.16g,%.16g,%.16g,%.16g,%.8g,%.16g,%.16g,%.8g,%.16g,%.16g\n",k,t,E/(2*B),Z/(2*B),(Y+D)/B,D/B,Y/B,sqrt(div/B),NN/B,RR/B,UN/B,S/B,sqrt(pp/B));
  if(k%32==0)fflush(stdout);
 };
 double t=0,t1;int k=0;
 #ifdef DENSE
 #include "resume.inc"
 #endif
 auto dump_stage=[&](V& v,int idx,int stage){
  if(idx<1024*sub || idx>=1088*sub)return;
  string id=to_string(N)+"_"+to_string(idx)+"_"+to_string(stage)+".f64";
  if(stage!=0){
   FILE* f=fopen(("stages/u_"+id).c_str(),"wb");if(!f)exit(24); V buf(B);
   for(int l=0;l<3;l++){LOOP{IDX;buf[j]=v[l*M+i];}fwrite(buf.data(),sizeof(double),B,f);}fclose(f);
  }
  FILE* f=fopen(("stages/p_"+id).c_str(),"wb");if(!f)exit(25);fwrite(p.data(),sizeof(double),B,f);fclose(f);
 };
 while(scanf("%lf",&t1)==1){
  if(t1<=t)continue;
  double dt=(t1-t)/sub;
  for(int z=0;z<sub;z++){
   rhs(u,k++,t); dump_stage(u,k-1,0);
   for(int i=0;i<3*M;i++)a[i]=u[i]+dt*g[i];
   rhs(a,-1,t); dump_stage(a,k-1,1);
   for(int i=0;i<3*M;i++)b[i]=.75*u[i]+.25*(a[i]+dt*g[i]);
   rhs(b,-1,t); dump_stage(b,k-1,2);
   for(int i=0;i<3*M;i++)u[i]=(u[i]+2*(b[i]+dt*g[i]))/3.;
   t+=dt;
  }
  t=t1;if(t>=T)break;
 }
 rhs(u,k,t);fftw_destroy_plan(fw);fftw_destroy_plan(bw);
}
