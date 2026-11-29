// ASTRO-09: planar rigid ellipsoid gravity-gradient torque, SI rotational units.
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
constexpr double PI=3.14159265358979323846, MU=3.98600435507e14;
struct P{double t,x,y,z;};
struct S{double a,w;};
int main(int argc,char**argv)try{
 if(argc!=3)return 2;
 ifstream in(argv[1]);vector<P> path;P p;while(in>>p.t>>p.x>>p.y>>p.z)path.push_back(p);
 if(path.size()<2)return 2;
 int n=stoi(argv[2]);if(n<1||n>32)return 2;
 cout<<setprecision(17)<<"axis_ratio,spin_sign,phase_deg,initial_period_h,final_period_h,delta_omega_rad_s,final_omega_rad_s\n";
 for(double ratio:{1.,1.3,1.7})for(int sign:{-1,1})for(int k=0;k<24;k++){
  double w0=sign*2*PI/(25*3600),phase=k*PI/12;
  S s{phase,w0};double asym=(ratio*ratio-1)/(ratio*ratio+1);
  for(size_t i=1;i<path.size();i++){
   auto a=path[i-1],b=path[i];double dt=b.t-a.t,h=dt/n;if(!(dt>0))return 3;
   auto f=[&](S q,double u){
    double x=(1-u)*a.x+u*b.x,y=(1-u)*a.y+u*b.y,z=(1-u)*a.z+u*b.z;
    double r2=x*x+y*y+z*z,r=sqrt(r2);
    if(!(r>6.371e6))throw runtime_error("invalid range");
    double nx=(x*cos(q.a)+y*sin(q.a))/r,ny=(-x*sin(q.a)+y*cos(q.a))/r;
    return S{q.w,3*MU*asym*nx*ny/(r*r*r)};
   };
   auto add=[](S a,S b,double h){return S{a.a+h*b.a,a.w+h*b.w};};
   for(int j=0;j<n;j++){
    double u=double(j)/n,v=(j+.5)/n,w=double(j+1)/n;
    S k1=f(s,u),k2=f(add(s,k1,h/2),v),k3=f(add(s,k2,h/2),v),k4=f(add(s,k3,h),w);
    s.a+=h*(k1.a+2*k2.a+2*k3.a+k4.a)/6;
    s.w+=h*(k1.w+2*k2.w+2*k3.w+k4.w)/6;
   }
  }
  if(!isfinite(s.w)||abs(s.w)<1e-15)return 4;
  cout<<ratio<<','<<sign<<','<<k*15<<",25,"<<2*PI/abs(s.w)/3600<<','<<s.w-w0<<','<<s.w<<'\n';
 }
 return 0;
}catch(const exception&e){cerr<<e.what()<<'\n';return 1;}
