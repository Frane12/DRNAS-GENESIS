// ASTRO-01: planar circular-Earth patched-conic research model, not ephemeris.
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <stdexcept>
using namespace std;
constexpr double pi=3.14159265358979323846, AU=149597870.7, MS=1.32712440018e11, ME=398600.4418, RE=6371., U=5.84;
const double VE=sqrt(MS/AU), Y=2*pi*AU/VE;
struct Orbit {double a,e,om,M0,n;};
Orbit orbit(double b,double inc) {
 double th=inc+2*atan(ME/(b*U*U)), vx=U*sin(th), vy=VE+U*cos(th);
 double a=1/(2/AU-(vx*vx+vy*vy)/MS), h=AU*vy, ex=vy*h/MS-1, ey=-vx*h/MS;
 double e=hypot(ex,ey), om=atan2(ey,ex), f=-om;
 if(!(a>0 && e<1)) throw runtime_error("nonelliptic orbit");
 double E=atan2(sqrt(1-e*e)*sin(f),e+cos(f));
 return {a,e,om,E-e*sin(E),sqrt(MS/(a*a*a))};
}
double period(double b,double inc){return 2*pi/orbit(b,inc).n/Y;}
double distance(Orbit o,double t){
 double M=remainder(o.M0+o.n*t,2*pi), E=M;
 for(int i=0;i<30;i++) E-=(E-o.e*sin(E)-M)/(1-o.e*cos(E));
 double x=o.a*(cos(E)-o.e),y=o.a*sqrt(1-o.e*o.e)*sin(E),q=2*pi*t/Y;
 return hypot(x*cos(o.om)-y*sin(o.om)-AU*cos(q),x*sin(o.om)+y*cos(o.om)-AU*sin(q));
}
double closest(double b,double inc,int k){
 auto o=orbit(b,inc); double lo=k*Y-3*86400,hi=k*Y+3*86400;
 for(int i=0;i<75;i++){double x=(2*lo+hi)/3,y=(lo+2*hi)/3;if(distance(o,x)<distance(o,y))hi=y;else lo=x;}
 return distance(o,(lo+hi)/2);
}
int main(int argc,char**argv){
 if(argc!=5)return 2;
 double inc=stod(argv[1])*pi/180,lo=stod(argv[2]),hi=stod(argv[3]);int years=stoi(argv[4]);
 if(!isfinite(inc)||!isfinite(lo)||!isfinite(hi)||inc<0||inc>pi||lo<10000||hi>1000000||lo>=hi||years<1||years>50)return 2;
 double p0=period(lo,inc),p1=period(hi,inc);
 if(!(p1>p0))return 3;
 double eff=RE*sqrt(1+2*ME/(RE*U*U));
 cout<<setprecision(15)<<"earth_years,asteroid_revolutions,center_b_km,width_km,center_miss_km,period_years,edge_left_km,edge_right_km\n";
 for(int k=1;k<=years;k++)for(int j=1;j<=2*years;j++){
  if(gcd(k,j)!=1)continue;
  double p=double(k)/j;if(p<=p0||p>=p1)continue;
  double a=lo,b=hi;for(int i=0;i<65;i++){double m=(a+b)/2;if(period(m,inc)<p)a=m;else b=m;}
  double c=(a+b)/2,d=closest(c,inc,k);
  if(d>1e-2)throw runtime_error("resonance residual");
  double l=max(lo,c-100),r=min(hi,c+100);
  if(closest(l,inc,k)<=eff||closest(r,inc,k)<=eff)continue;
  double x=l,y=c;for(int i=0;i<55;i++){double m=(x+y)/2;if(closest(m,inc,k)>eff)x=m;else y=m;}l=(x+y)/2;
  x=c;y=r;for(int i=0;i<55;i++){double m=(x+y)/2;if(closest(m,inc,k)<eff)x=m;else y=m;}r=(x+y)/2;
  cout<<k<<','<<j<<','<<c<<','<<r-l<<','<<d<<','<<period(c,inc)<<','<<l<<','<<r<<'\n';
 }
}
