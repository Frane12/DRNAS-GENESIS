#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>
#include <algorithm>
using namespace std;
using S=array<double,6>; // x,y,vx,vy,external work,dissipated heat
struct Model{int a,b,c,d,sign;double k,w,g,A,f;};
struct Result{double H,peak,at,xf,yf,vxf,vyf,work,heat,res,maxres;};
double ip(double x,int a){double r=1;while(a-->0)r*=x;return r;}
array<double,3> poly(Model m,double x,double y){return {ip(x,m.a)*ip(y,m.b)+m.sign*ip(x,m.c)*ip(y,m.d), (m.a?m.a*ip(x,m.a-1)*ip(y,m.b):0)+m.sign*(m.c?m.c*ip(x,m.c-1)*ip(y,m.d):0), (m.b?m.b*ip(x,m.a)*ip(y,m.b-1):0)+m.sign*(m.d?m.d*ip(x,m.c)*ip(y,m.d-1):0)};}
double H(Model m,S z){auto p=poly(m,z[0],z[1]);return .5*(z[2]*z[2]+z[3]*z[3]+z[0]*z[0]+m.w*m.w*z[1]*z[1])+m.k*p[0]*p[0];}
S rhs(Model m,double t,S z,int fault){auto p=poly(m,z[0],z[1]);double F=m.A*cos(m.f*t), D=m.g*(z[2]*z[2]+z[3]*z[3]);return {z[2],z[3],-z[0]-2*m.k*p[0]*p[1]-m.g*z[2]+F,-m.w*m.w*z[1]-2*m.k*p[0]*p[2]-m.g*z[3],fault==1?0:F*z[2],fault==2?0:D};}
S add(S x,S y,double h){for(int j=0;j<6;j++)x[j]+=h*y[j];return x;}
Result run(Model m,double dt,double x0=1,double y0=0,int fault=0){S z={x0,y0,0,0,0,0};double h0=H(m,z),peak=0,at=0,mr=0;int N=lround(20/dt);for(int i=0;i<=N;i++){double t=i*dt,e=.5*(z[3]*z[3]+m.w*m.w*z[1]*z[1]);if(e>peak){peak=e;at=t;}mr=max(mr,abs(H(m,z)-h0-z[4]+z[5]));if(i==N)break;auto a=rhs(m,t,z,fault),b=rhs(m,t+dt/2,add(z,a,dt/2),fault),c=rhs(m,t+dt/2,add(z,b,dt/2),fault),d=rhs(m,t+dt,add(z,c,dt),fault);for(int j=0;j<6;j++)z[j]+=dt*(a[j]+2*b[j]+2*c[j]+d[j])/6;}return {h0,peak,at,z[0],z[1],z[2],z[3],z[4],z[5],H(m,z)-h0-z[4]+z[5],mr};}
void row(ostream&o,int id,Model m,double dt,double x0,double y0,int fault,Result r){o<<id<<','<<m.a<<','<<m.b<<','<<m.c<<','<<m.d<<','<<m.sign<<','<<m.k<<','<<m.w<<','<<m.g<<','<<m.A<<','<<m.f<<','<<dt<<','<<x0<<','<<y0<<','<<fault<<','<<r.H<<','<<r.peak<<','<<r.at<<','<<r.xf<<','<<r.yf<<','<<r.vxf<<','<<r.vyf<<','<<r.work<<','<<r.heat<<','<<r.res<<','<<r.maxres<<'\n';}
void header(ostream&o){o<<setprecision(17)<<"id,a,b,c,d,sign,k,w,g,A,f,dt,x0,y0,fault,H0,peak,tpeak,xf,yf,vxf,vyf,work,heat,res,maxres\n";}
int main(){vector<pair<int,int>> mons;for(int degree:{2,3})for(int a=0;a<=degree;a++)mons.push_back({a,degree-a});vector<pair<Model,Result>> all;ofstream out("search.csv");header(out);int id=0;for(int i=0;i<(int)mons.size();i++)for(int j=i+1;j<(int)mons.size();j++)for(int s:{-1,1})for(double k:{.125,.5,1.0})for(double w:{.5,1.,1.5,2.}){auto [a,b]=mons[i];auto [c,d]=mons[j];Model m{a,b,c,d,s,k,w,0,0,0};auto r=run(m,.01);row(out,id++,m,.01,1,0,0,r);all.push_back({m,r});}vector<int> order(all.size());for(int i=0;i<id;i++)order[i]=i;sort(order.begin(),order.end(),[&](int i,int j){return all[i].second.peak/all[i].second.H>all[j].second.peak/all[j].second.H;});ofstream fine("fine.csv"),rob("robust.csv"),dr("driven.csv"),ctrl("anomalies.csv");header(fine);header(rob);header(dr);header(ctrl);for(int j=0;j<16;j++){int i=order[j];auto m=all[i].first;row(fine,i,m,.002,1,0,0,run(m,.002));for(double x:{.8,1.,1.2})for(double y:{-.05,0.,.05})row(rob,i,m,.001,x,y,0,run(m,.001,x,y));}int i=order[0];auto m=all[i].first;int d=0;for(double g:{.02,.1,.2})for(double A:{.1,.3})for(double f:{.5,1.,1.5,2.}){m.g=g;m.A=A;m.f=f;row(dr,d++,m,.002,1,0,0,run(m,.002));}m.g=.1;m.A=.3;m.f=1;for(int fault:{0,1,2})row(ctrl,fault,m,.002,1,0,fault,run(m,.002,1,0,fault));cout<<id<<" generated; best id "<<i<<" fraction "<<all[i].second.peak/all[i].second.H<<'\n';}
