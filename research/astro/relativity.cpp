// ASTRO-02 Newtonian barycentric N-body integrator (km, s).
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
using V=array<double,3>; using B=array<double,6>; using S=vector<B>;
V sub(V a,V b){for(int k=0;k<3;k++)a[k]-=b[k];return a;}
V pos(B a){return {a[0],a[1],a[2]};} V vel(B a){return {a[3],a[4],a[5]};}
double dot(V a,V b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
double norm(V a){return sqrt(dot(a,a));}
// Leading solar Schwarzschild test-particle 1PN term, heliocentric relative coordinates.
constexpr double C=299792.458, PI=3.14159265358979323846;
constexpr double CENTURY_SECONDS=36525.0*86400.0;
static_assert(CENTURY_SECONDS==3155760000.0,"Julian century conversion");
int pn_mode=0;
S deriv(const S& s,const vector<double>& mu){
 S d(s.size());
 for(size_t i=0;i<s.size();i++) {
  for(int k=0;k<3;k++)d[i][k]=s[i][k+3];
  for(size_t j=0;j<s.size();j++) if(i!=j&&mu[j]>0){
   V r=sub(pos(s[j]),pos(s[i]));double q=norm(r);
   if(!(q>1&&isfinite(q)))throw runtime_error("singular separation");
   double f=mu[j]/(q*q*q);
   for(int k=0;k<3;k++)d[i][k+3]+=f*r[k];
  }
 }
 if(pn_mode)for(size_t i=1;i<s.size();i++){
   if(pn_mode==2&&i!=s.size()-1)continue;
   V r=sub(pos(s[i]),pos(s[0])),v=sub(vel(s[i]),vel(s[0]));
   double q=norm(r),f=mu[0]/(C*C*q*q*q);
   for(int k=0;k<3;k++)d[i][k+3]+=f*((4*mu[0]/q-dot(v,v))*r[k]+4*dot(r,v)*v[k]);
 }
 return d;
}
S add(S a,const S& b,double h){for(size_t i=0;i<a.size();i++)for(int k=0;k<6;k++)a[i][k]+=h*b[i][k];return a;}
S rk(const S& s,const vector<double>& mu,double h){
 S a=deriv(s,mu),b=deriv(add(s,a,h/2),mu),c=deriv(add(s,b,h/2),mu),d=deriv(add(s,c,h),mu);
 S r=s;for(size_t i=0;i<s.size();i++)for(int k=0;k<6;k++)r[i][k]+=h*(a[i][k]+2*b[i][k]+2*c[i][k]+d[i][k])/6;return r;
}
double range(const S& s,int earth,int ast){return norm(sub(pos(s[ast]),pos(s[earth])));}
double slope(const S& s,int earth,int ast){return dot(sub(pos(s[ast]),pos(s[earth])),sub(vel(s[ast]),vel(s[earth])));}
V hermite(V a,V va,V b,V vb,double h,double u){
 V r{};double u2=u*u,u3=u2*u;
 for(int k=0;k<3;k++)r[k]=(2*u3-3*u2+1)*a[k]+(u3-2*u2+u)*h*va[k]+(-2*u3+3*u2)*b[k]+(u3-u2)*h*vb[k];return r;
}
// Isolated Sun + massless Mercury: pericenter direction from cubic Hermite radial root.
int mercury(double h,int mode){
 pn_mode=mode;
 double mu0=132712440041.279419,a=57909050.,e=.20563,rp=a*(1-e);
 S s(2);s[1]={rp,0,0,0,sqrt(mu0*(1+e)/rp),0};vector<double> mu{mu0,0};
 double end=10*365.25*86400,t=0,first=0,last=0,angle0=0,angle1=0;int n=0;
 while(t<end){
  double dt=min(h,end-t);S z=rk(s,mu,dt);
  if(dot(pos(s[1]),vel(s[1]))<0&&dot(pos(z[1]),vel(z[1]))>=0){
   V a=pos(s[1]),b=pos(z[1]),va=vel(s[1]),vb=vel(z[1]);
   double lo=0,hi=1;
   for(int j=0;j<48;j++){
    double u=(lo+hi)/2;V r=hermite(a,va,b,vb,dt,u),v{};
    for(int k=0;k<3;k++)v[k]=((6*u*u-6*u)*a[k]+(-6*u*u+6*u)*b[k])/dt+(3*u*u-4*u+1)*va[k]+(3*u*u-2*u)*vb[k];
    if(dot(r,v)<0)lo=u;else hi=u;
   }
   double u=(lo+hi)/2;V r=hermite(a,va,b,vb,dt,u);double ang=atan2(r[1],r[0]);
   if(n==0){first=t+dt*u;angle0=ang;}last=t+dt*u;angle1=ang;++n;
  }
  s=z;t+=dt;
 }
 if(n<2)return 3;
 cout<<setprecision(17)<<n<<' '<<(angle1-angle0)*180/PI*3600*CENTURY_SECONDS/(last-first)<<'\n';return 0;
}
int main(int argc,char**argv)try{
 if(argc==4&&string(argv[1])=="mercury")return mercury(stod(argv[2]),stoi(argv[3]));
 if(argc!=8)return 2;
 pn_mode=stoi(argv[7]);if(pn_mode<0||pn_mode>2)return 2;
 ifstream in(argv[1]);int n,earth,ast;in>>n>>earth>>ast;
 if(n<3||n>32||earth<0||ast<0||earth>=n||ast>=n||earth==ast)return 2;
 S s(n);vector<double> mu(n);for(int i=0;i<n;i++){in>>mu[i];for(double& x:s[i])in>>x;}
 if(!in||mu[ast]!=0)return 2;
 double end=stod(argv[2])*86400,tol=stod(argv[3]),cap=stod(argv[4])*3600;
 if(!(end>0&&tol>0&&cap>0))return 2;
 ofstream track(argv[5]),enc(argv[6]);if(!track||!enc)return 2;
 track<<setprecision(17)<<"seconds,index,x,y,z,vx,vy,vz\n";enc<<setprecision(17)<<"seconds,distance_km\n";
 auto save=[&](double t){for(int i=0;i<n;i++){track<<t<<','<<i;for(double x:s[i])track<<','<<x;track<<'\n';}};
 save(0);double t=0,next=min(86400.,end),h=cap;long accepted=0,rejected=0;
 while(t<end){
  if(accepted+rejected>4000000)throw runtime_error("step budget");
  if(range(s,earth,ast)<6371)throw runtime_error("Earth surface crossed; point mass model stopped");
  double v=norm(sub(vel(s[ast]),vel(s[earth])));
  h=min({h,cap,next-t,0.05*range(s,earth,ast)/max(v,0.01)});
  if(h<0.001)throw runtime_error("step underflow");
  S full=rk(s,mu,h),half=rk(rk(s,mu,h/2),mu,h/2);
  double err=0;for(int i=0;i<n;i++)for(int k=0;k<6;k++){
    double delta=(half[i][k]-full[i][k])/15;
    if(!isfinite(delta))throw runtime_error("nonfinite state");
    err=max(err,abs(delta)/(k<3?tol:tol/10000));
    half[i][k]+=delta;
  }
  if(err>1){h*=max(0.1,0.9*pow(err,-0.2));++rejected;continue;}
  if(slope(s,earth,ast)<0&&slope(half,earth,ast)>=0){
   V a=sub(pos(s[ast]),pos(s[earth])),b=sub(pos(half[ast]),pos(half[earth]));
   V va=sub(vel(s[ast]),vel(s[earth])),vb=sub(vel(half[ast]),vel(half[earth]));
   double lo=0,hi=1;
   for(int i=0;i<55;i++){double x=(2*lo+hi)/3,y=(lo+2*hi)/3;if(norm(hermite(a,va,b,vb,h,x))<norm(hermite(a,va,b,vb,h,y)))hi=y;else lo=x;}
   double u=(lo+hi)/2,miss=norm(hermite(a,va,b,vb,h,u));
   if(miss<6371)throw runtime_error("Earth surface crossed in interpolated step");
   enc<<t+h*u<<','<<miss<<'\n';
  }
  s=half;t+=h;++accepted;
  if(next-t<1e-6){t=next;save(t);next=min(end,next+86400);}
  h*=clamp(0.9*pow(max(err,1e-12),-0.2),0.3,2.);
 }
 cout<<accepted<<' '<<rejected<<'\n';return 0;
}catch(const exception& e){cerr<<e.what()<<'\n';return 1;}
