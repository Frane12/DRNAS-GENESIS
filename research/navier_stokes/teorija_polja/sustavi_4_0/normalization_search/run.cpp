#include "flow.hpp"
#include <map>
#include <tuple>
#include <iostream>
using namespace drnas;
int main(int argc,char**argv){
 if(argc!=6)return 2;
 int n=atoi(argv[2]);double nu=.02,hmax=atof(argv[3]),Tend=atof(argv[4]),cfl=atof(argv[5]);Solver s(n,nu,2);
 map<tuple<int,int,int>,V> init;
 ifstream in(argv[1]);int x,y,z;double a,b,c,d,e,f;while(in>>x>>y>>z>>a>>b>>c>>d>>e>>f)init[{x,y,z}]={C(a,b),C(c,d),C(e,f)};
 for(size_t j=0;j<s.ks.size();j++){auto k=s.ks[j];auto p=init.find({k.x,k.y,k.z});if(p!=init.end())s.u[j]=p->second;project(k,s.u[j]);}
 auto norm2=[&](Field &u){double v=0;for(size_t j=0;j<u.size();j++)v+=s.ks[j].m*ip(u[j],u[j]);return v;};
 auto RHS=[&](Field &u,Field &r){s.rhs(u,r);for(size_t j=0;j<u.size();j++)for(int k=0;k<3;k++)r[j][k]+=nu*s.ks[j].l*u[j][k];};
 Field u0=s.u,w=s.u,b1=s.u,b2=s.u,b3=s.u,b4=s.u;
 double t=0,heat_loss=0,nonlinerr=0,peakZ=0,peakT=0,first01=-1,first0001=-1,maxTail=0;int steps=0;
 cout<<setprecision(17)<<"t,U,Z,A,P,D,Y,c,lambda1,tail,energy_defect,nonlin_defect,steps,peakZ,peakT,first01,first0001\n";
 auto observe=[&](bool print){
  s.rhs(s.u,s.f,true);double U=0,Z=0,A=0,P=0,M=0,tail=0;
  for(size_t j=0;j<s.ks.size();j++){
   auto k=s.ks[j];double w=k.m*ip(s.u[j],s.u[j]);U+=w;Z+=k.l*w;A+=k.l*k.l*w;
   P+=k.l*k.m*ip(s.u[j],s.f[j])+nu*k.l*k.l*w;if(k.l==1)M+=w;
   if(5*max({abs(k.x),abs(k.y),abs(k.z)})>=4*s.K)tail+=k.l*w;
  }
  if(Z>peakZ){peakZ=Z;peakT=t;}maxTail=max(maxTail,tail/Z);
  if(first01<0&&U<=.01)first01=t;if(first0001<0&&U<=.0001)first0001=t;
  if(print)cout<<t<<","<<U<<","<<Z<<","<<A<<","<<P<<","<<nu*A<<","<<P-nu*A<<","<<Z/U<<","<<M/U<<","<<tail/Z<<","<<U+heat_loss-1<<","<<nonlinerr<<","<<steps<<","<<peakZ<<","<<peakT<<","<<first01<<","<<first0001<<"\n";
  return U;
 };
 auto heat=[&](double h){double pre=norm2(s.u);for(size_t j=0;j<s.u.size();j++)for(int k=0;k<3;k++)s.u[j][k]*=exp(-nu*s.ks[j].l*h);heat_loss+=pre-norm2(s.u);};
 observe(true);
 vector<double> targets;for(int i=1;i<=20;i++)targets.push_back(i*.25);for(int i=6;i<=50;i++)targets.push_back(i);for(int i=55;i<=int(Tend);i+=5)targets.push_back(i);if(targets.back()!=Tend)targets.push_back(Tend);
 for(double target:targets){
  if(target>Tend)break;
  while(t<target-1e-12){
   double h=min({hmax,cfl/(s.K*max(1e-12,s.vmax)),target-t});heat(h/2);double ua=norm2(s.u);
   RHS(s.u,b1);for(size_t j=0;j<w.size();j++)for(int k=0;k<3;k++)w[j][k]=s.u[j][k]+h*b1[j][k]/2.;
   RHS(w,b2);for(size_t j=0;j<w.size();j++)for(int k=0;k<3;k++)w[j][k]=s.u[j][k]+h*b2[j][k]/2.;
   RHS(w,b3);for(size_t j=0;j<w.size();j++)for(int k=0;k<3;k++)w[j][k]=s.u[j][k]+h*b3[j][k];
   RHS(w,b4);for(size_t j=0;j<w.size();j++){for(int k=0;k<3;k++)s.u[j][k]+=h*(b1[j][k]+2.*b2[j][k]+2.*b3[j][k]+b4[j][k])/6.;project(s.ks[j],s.u[j]);}
   nonlinerr=max(nonlinerr,abs(norm2(s.u)-ua)/max(1e-200,ua));heat(h/2);t+=h;steps++;observe(false);
  }
  observe(true);cout.flush();
 }
 cerr<<"maxTail="<<maxTail<<"\n";return 0;
}
