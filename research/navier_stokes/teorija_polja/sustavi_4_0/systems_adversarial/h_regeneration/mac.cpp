// FP64 conservative positive-face MAC, 2pi torus. FFTW unnormalised transforms.
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <vector>
#include <stdexcept>
using namespace std;
extern "C" {
struct fftw_plan_s;
using Plan=fftw_plan_s*;
using Complex=double[2];
Plan fftw_plan_dft_r2c_3d(int,int,int,double*,Complex*,unsigned);
Plan fftw_plan_dft_c2r_3d(int,int,int,Complex*,double*,unsigned);
void fftw_execute(Plan);
void fftw_destroy_plan(Plan);
}
using V=vector<double>;
using Field=array<V,3>;
struct Mac {
 int n,m,w,r;
 double nu,h;
 V a,b,c,L,wt,flux;
 vector<int> band;
 Plan fw,bw;
 Mac(int n,double nu):n(n),m(n*n*n),w(n/2+1),r(n*n*w),nu(nu),h(2*acos(-1.)/n),
   a(m),b(2*r),c(2*r),L(r),wt(r),flux(m),band(r) {
   for(int i=0;i<r;i++){
     int x=i%w,y=i/w%n,z=i/(n*w);
     y=min(y,n-y); z=min(z,n-z);
     auto sym=[&](int k){return pow(2*sin(k*h/2)/h,2);};
     L[i]=sym(x)+sym(y)+sym(z);
     wt[i]=(x==0||x==n/2?1.:2.)/(double(m)*m);
     int k=x*x+y*y+z*z;
     band[i]=k<4?0:k<16?1:k<64?2:k<256?3:4;
   }
   fw=fftw_plan_dft_r2c_3d(n,n,n,a.data(),(Complex*)b.data(),64);
   bw=fftw_plan_dft_c2r_3d(n,n,n,(Complex*)b.data(),a.data(),64);
 }
 ~Mac(){fftw_destroy_plan(fw);fftw_destroy_plan(bw);}
 Field zeros(){return {V(m),V(m),V(m)};}
 // action(i,i+e_j), split into contiguous ranges
 template<typename T> void pairs(int j,T action){
   const int d=j==0?1:j==1?n:n*n, step=d*n;
   for(int start=0;start<m;start+=step){
     for(int i=start;i<start+step-d;i++)action(i,i+d);
     for(int i=start+step-d;i<start+step;i++)action(i,i+d-step);
   }
 }
 void rhs(const Field &u,Field &f){
   for(int d=0;d<3;d++){
     fill(f[d].begin(),f[d].end(),0.);
     for(int j=0;j<3;j++){
       pairs(d,[&](int i,int p){flux[i]=(u[j][i]+u[j][p])*(-.25/h);});
       pairs(j,[&](int i,int p){flux[i]=flux[i]*(u[d][i]+u[d][p])+nu/(h*h)*(u[d][p]-u[d][i]);});
       for(int i=0;i<m;i++)f[d][i]+=flux[i];
       pairs(j,[&](int i,int p){f[d][p]-=flux[i];});
     }
   }
   fill(a.begin(),a.end(),0.);
   for(int j=0;j<3;j++)pairs(j,[&](int i,int p){a[p]+=(f[j][p]-f[j][i])/h;});
   fftw_execute(fw);
   for(int i=1;i<r;i++){b[2*i]/=-m*L[i];b[2*i+1]/=-m*L[i];}
   b[0]=b[1]=0;fftw_execute(bw);
   for(int j=0;j<3;j++)pairs(j,[&](int i,int p){f[j][i]-=(a[p]-a[i])/h;});
 }
 void log(double t,const Field &u,const Field &f,Field &s,Field &j,Field &g){
   for(int d=0;d<3;d++)for(int i=0;i<m;i++)s[d][i]=u[d][i]+f[d][i];
   rhs(s,j);
   for(int d=0;d<3;d++)for(int i=0;i<m;i++)s[d][i]=u[d][i]-f[d][i];
   rhs(s,g);
   double E=0,Z=0,Y=0,Yp=0,D=0,Dp=0,div=0,divf=0,tail=0;
   double F[5]={},Yb[5]={};
   V v(m),q(m);
   for(int d=0;d<3;d++){
     pairs(d,[&](int i,int p){v[p]+=(u[d][p]-u[d][i])/h;q[p]+=(f[d][p]-f[d][i])/h;});
     copy(u[d].begin(),u[d].end(),a.begin());fftw_execute(fw);c=b;
     copy(f[d].begin(),f[d].end(),a.begin());fftw_execute(fw);
     for(int i=0;i<r;i++){
       int z=2*i;
       double uu=wt[i]*(c[z]*c[z]+c[z+1]*c[z+1]),uf=wt[i]*(c[z]*b[z]+c[z+1]*b[z+1]);
       double ff=wt[i]*(b[z]*b[z]+b[z+1]*b[z+1]);
       double l=L[i];
       E+=.5*uu;Z+=.5*l*uu;Y+=l*uf;D+=nu*l*l*uu;Dp+=2*nu*l*l*uf;Yp+=l*ff;
       F[band[i]]+=uf+nu*l*uu;Yb[band[i]]+=l*uf;
       if(l>pow(2*sin(acos(-1.)/3)/h,2))tail+=nu*l*l*uu;
     }
     for(int i=0;i<m;i++)a[i]=(j[d][i]-g[d][i])/2;
     fftw_execute(fw);
     for(int i=0;i<r;i++)Yp+=wt[i]*L[i]*(c[2*i]*b[2*i]+c[2*i+1]*b[2*i+1]);
   }
   for(int i=0;i<m;i++){div+=v[i]*v[i];divf+=q[i]*q[i];}
   for(double x:{t,E,Z,Y,Yp,D,Dp,sqrt(div/m),sqrt(divf/m),tail/D})cout<<x<<',';
   for(double x:F)cout<<x<<',';
   for(int i=0;i<5;i++)cout<<Yb[i]<<(i==4?'\n':',');
   cout.flush();
   if(!(isfinite(Yp)&&div/m<1.e-14))throw runtime_error("invalid state");
 }
};
int main(int argc,char**argv){
 if(argc!=9)return 1;
 int n=stoi(argv[1]),stride=stoi(argv[5]);double nu=stod(argv[2]),dt=stod(argv[3]),T=stod(argv[4]);
 int steps=lround(T/dt); if(n%2||stride<=0||abs(T-steps*dt)>1e-8)return 2;
 Mac mac(n,nu);
 auto u=mac.zeros(),s=u,f=u,g=u,j=u;
 if(string(argv[6])=="ref"){
   for(int z=0;z<n;z++)for(int y=0;y<n;y++)for(int x=0;x<n;x++){
     int i=(z*n+y)*n+x;
     double X=mac.h*(x+.5),Y=mac.h*(y+.5),Z=mac.h*(z+.5);
     u[0][i]=sin(Y)+.12*cos(Z);u[1][i]=.12*sin(Z);u[2][i]=cos(X)+.12*cos(Y);
   }
 }else{
   ifstream in(argv[6],ios::binary);
   for(auto &v:u)in.read((char*)v.data(),8*mac.m);
   if(!in)return 3;
 }
 int save=stoi(argv[7]);ofstream out;
 if(save){out.open(argv[8],ios::binary);out.exceptions(ios::failbit|ios::badbit);}
 cout<<setprecision(17)<<"t,E,Z,Y,Yp,D,Dp,div,divf,tail,F0,F1,F2,F3,F4,Y0,Y1,Y2,Y3,Y4\n";
 for(int k=0;k<=steps;k++){
   mac.rhs(u,f);
   if(k%stride==0||k==steps)mac.log(k*dt,u,f,s,j,g);
   if(save&&k%save==0)for(auto &v:u)out.write((char*)v.data(),8*mac.m);
   if(k==steps)break;
   for(int d=0;d<3;d++)for(int i=0;i<mac.m;i++)s[d][i]=u[d][i]+dt*f[d][i];
   mac.rhs(s,f);
   for(int d=0;d<3;d++)for(int i=0;i<mac.m;i++)s[d][i]=.75*u[d][i]+.25*(s[d][i]+dt*f[d][i]);
   mac.rhs(s,f);
   for(int d=0;d<3;d++)for(int i=0;i<mac.m;i++)u[d][i]+=2./3*(s[d][i]+dt*f[d][i]-u[d][i]);
 }
}
