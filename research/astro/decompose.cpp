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
double A2=-2.9e-14;
double radiation_m_s2=0;
double R3=0,R4=0,theta1=0;
double thermal_response(double x){return x/(1+x+0.5*x*x);}
double thermal_shape(double u){
 if(theta1==0)return u*u;
 return u*u*thermal_response(theta1/pow(u,1.5))/thermal_response(theta1);
}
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
 // Operator 1: EIH point masses in GR, Newtonian source accelerations in 1PN terms.
 if(pn_mode&1){
  S N=d;vector<double> U(s.size(),0);
  for(size_t i=0;i<s.size();i++)for(size_t j=0;j<s.size();j++)if(i!=j&&mu[j]>0)U[i]+=mu[j]/norm(sub(pos(s[i]),pos(s[j])));
  for(size_t i=0;i<s.size();i++)for(size_t j=0;j<s.size();j++)if(i!=j&&mu[j]>0){
   V r=sub(pos(s[j]),pos(s[i])),vi=vel(s[i]),vj=vel(s[j]),aj=vel(N[j]),dv=sub(vi,vj);
   double q=norm(r),fac=mu[j]/(q*q*q*C*C);
   double F=dot(vi,vi)+2*dot(vj,vj)-4*dot(vi,vj)-1.5*pow(dot(r,vj)/q,2)-4*U[i]-U[j]+.5*dot(r,aj);
   double Vterm=-4*dot(r,vi)+3*dot(r,vj);
   for(int k=0;k<3;k++)d[i][k+3]+=fac*(r[k]*F+dv[k]*Vterm+3.5*q*q*aj[k]);
  }
 }
 // Operator 2: fixed-axis terrestrial quadrupole, including reaction on Earth.
 if(pn_mode&2){
  const size_t earth=3;const double R=6378.1363,J2=1.08262668e-3;
  if(s.size()<=earth)throw runtime_error("Earth required for J2");
  // ICRF pole approximation at J2000; no precession/nutation.
  V pole{0,0,1};
  for(size_t i=0;i<s.size();i++)if(i!=earth){
   V r=sub(pos(s[i]),pos(s[earth]));double q=norm(r),z=dot(r,pole),f=1.5*J2*mu[earth]*R*R/pow(q,5);
   for(int k=0;k<3;k++){
    double da=f*((5*z*z/(q*q)-1)*r[k]-2*z*pole[k]);
    d[i][k+3]+=da;d[earth][k+3]-=mu[i]/mu[earth]*da;
   }
  }
 }
 // Operator 4: empirical transverse acceleration, A2 in AU/day^2.
 if(pn_mode&4){
  size_t i=s.size()-1;V r=sub(pos(s[i]),pos(s[0])),v=sub(vel(s[i]),vel(s[0]));
  double q=norm(r),radial=dot(v,r)/(q*q);for(int k=0;k<3;k++)v[k]-=radial*r[k];
  double f=A2*149597870.7/(86400.0*86400.0)*thermal_shape(149597870.7/q)/norm(v);
  for(int k=0;k<3;k++)d[i][k+3]+=f*v[k];
 }
 // Radial solar radiation pressure on the massless asteroid, 1/r^2.
 if(radiation_m_s2!=0||R3!=0||R4!=0){
  size_t i=s.size()-1;V r=sub(pos(s[i]),pos(s[0]));double q=norm(r);
  double u=149597870.7/q;
  double f=(radiation_m_s2*u*u+R3*u*u*u+R4*u*u*u*u)/1000.0/q;
  for(int k=0;k<3;k++)d[i][k+3]+=f*r[k];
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
 if(argc!=13)return 2;
 R3=stod(argv[10]);R4=stod(argv[11]);theta1=stod(argv[12]);
 if(!isfinite(R3)||!isfinite(R4)||!isfinite(theta1)||abs(R3)>1e-9||abs(R4)>1e-9||theta1<0||theta1>1000)return 2;
 radiation_m_s2=stod(argv[9]);if(!isfinite(radiation_m_s2)||radiation_m_s2<0||radiation_m_s2>1e-9)return 2;
 pn_mode=stoi(argv[7]);A2=stod(argv[8]);if(pn_mode<0||pn_mode>7||!isfinite(A2)||abs(A2)>1e-12)return 2;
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
