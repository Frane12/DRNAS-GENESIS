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
double a2_before=0,a2_after=0,switch_time=0;
constexpr double AU=149597870.7,DAY=86400.;
S deriv(const S& s,const vector<double>& mu,double t){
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
 size_t i=s.size()-1;
 V r=sub(pos(s[i]),pos(s[0])),v=sub(vel(s[i]),vel(s[0]));
 double q=norm(r),a2=(t<switch_time?a2_before:a2_after);
 V tangent=v;double radial=dot(v,r)/(q*q);
 for(int k=0;k<3;k++)tangent[k]-=radial*r[k];
 double z=norm(tangent);
 if(!(q>0&&z>0))throw runtime_error("degenerate heliocentric state");
 double a=a2*AU/(DAY*DAY)*(AU/q)*(AU/q);
 for(int k=0;k<3;k++)d[i][k+3]+=a*tangent[k]/z;
 return d;
}
S add(S a,const S& b,double h){for(size_t i=0;i<a.size();i++)for(int k=0;k<6;k++)a[i][k]+=h*b[i][k];return a;}
S rk(const S& s,const vector<double>& mu,double h,double t){
 S a=deriv(s,mu,t),b=deriv(add(s,a,h/2),mu,t+h/2),c=deriv(add(s,b,h/2),mu,t+h/2),d=deriv(add(s,c,h),mu,nextafter(t+h,t));
 S r=s;for(size_t i=0;i<s.size();i++)for(int k=0;k<6;k++)r[i][k]+=h*(a[i][k]+2*b[i][k]+2*c[i][k]+d[i][k])/6;return r;
}
double range(const S& s,int earth,int ast){return norm(sub(pos(s[ast]),pos(s[earth])));}
double slope(const S& s,int earth,int ast){return dot(sub(pos(s[ast]),pos(s[earth])),sub(vel(s[ast]),vel(s[earth])));}
V hermite(V a,V va,V b,V vb,double h,double u){
 V r{};double u2=u*u,u3=u2*u;
 for(int k=0;k<3;k++)r[k]=(2*u3-3*u2+1)*a[k]+(u3-2*u2+u)*h*va[k]+(-2*u3+3*u2)*b[k]+(u3-u2)*h*vb[k];return r;
}
int main(int argc,char**argv)try{
 if(argc!=10)return 2;
 ifstream in(argv[1]);int n,earth,ast;in>>n>>earth>>ast;
 if(n<3||n>32||earth<0||ast<0||earth>=n||ast>=n||earth==ast)return 2;
 S s(n);vector<double> mu(n);for(int i=0;i<n;i++){in>>mu[i];for(double& x:s[i])in>>x;}
 if(!in||mu[ast]!=0)return 2;
 double end=stod(argv[2])*86400,tol=stod(argv[3]),cap=stod(argv[4])*3600;
 a2_before=stod(argv[7]);a2_after=stod(argv[8]);switch_time=stod(argv[9])*DAY;
 if(!(end>0&&tol>0&&cap>0&&isfinite(a2_before)&&isfinite(a2_after)&&abs(a2_before)<=1e-10&&abs(a2_after)<=1e-10&&switch_time>=0&&switch_time<=end&&ast==n-1))return 2;
 ofstream track(argv[5]),enc(argv[6]);if(!track||!enc)return 2;
 track<<setprecision(17)<<"seconds,index,x,y,z,vx,vy,vz\n";enc<<setprecision(17)<<"seconds,distance_km\n";
 auto save=[&](double t){for(int i=0;i<n;i++){track<<t<<','<<i;for(double x:s[i])track<<','<<x;track<<'\n';}};
 save(0);double t=0,next=min(86400.,end),h=cap;long accepted=0,rejected=0;
 while(t<end){
  if(accepted+rejected>4000000)throw runtime_error("step budget");
  if(range(s,earth,ast)<6371)throw runtime_error("Earth surface crossed; point mass model stopped");
  double v=norm(sub(vel(s[ast]),vel(s[earth])));
  h=min({h,cap,next-t,0.05*range(s,earth,ast)/max(v,0.01)});
  if(t<switch_time)h=min(h,switch_time-t);
  if(h<0.001)throw runtime_error("step underflow");
  S full=rk(s,mu,h,t),half=rk(rk(s,mu,h/2,t),mu,h/2,t+h/2);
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
