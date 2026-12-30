// Diagnostic driver. The solver, pressure projection and time stepper live upstream.
#include "../../jni/flow.hpp"
#include <iostream>
using namespace drnas;
void initial(Solver &g, const string &name) {
  if(name=="nemP" || name=="nemM" || name=="tg" || name=="s12") {
    g.init(name=="nemP"?2:name=="nemM"?3:name=="tg"?4:0); return;
  }
  double e=name=="s0"?0:name=="s06"?.06:name=="s24"?.24:.12;
  int n=g.n;
  for(int j=0;j<g.nn;j++) {
    double x=2*pi*(j%n)/n, y=2*pi*(j/n%n)/n, z=2*pi*(j/n/n)/n;
    double a=sin(y)+e*cos(z), b=e*sin(z), c=cos(x)+e*cos(y);
    if(name=="tuned"||name=="near") {
      double f=cos(x-y-z), r=(name=="near"?-.706:-.7)*cos(x-y), v=cos(y+z), w=.1*sin(x-2*y-2*z);
      a=-f+cos(y)-2*r; b=-2*f-v-2*r-w; c=f+v+2*r+w;
    }
    if(name=="plane") {a=-sin(y); b=sin(2*x); c=0;}
    if(name=="abc") {a=sin(z)+cos(y); b=sin(x)+cos(z); c=sin(y)+cos(x);}
    if(name=="pair"||name=="phase"||name=="reversed")
      c+=(name=="phase"?-.5:.5)*sin(x)*sin(y);
    double sign=name=="reversed"?-1:1;
    g.U[0][j]=sign*a;g.U[1][j]=sign*b;g.U[2][j]=sign*c;
  }
  for(int i=0;i<3;i++) {
    g.fft(g.U[i]);
    for(size_t j=0;j<g.ks.size();j++) g.u[j][i]=g.buf[g.ks[j].j];
  }
  for(size_t j=0;j<g.ks.size();j++) project(g.ks[j],g.u[j]);
}
int main(int argc,char **argv) {
  if(argc!=7) return 2;
  string name=argv[1], root=argv[6];
  int n=stoi(argv[2]);
  double dt=stod(argv[3]), T=stod(argv[4]), save=stod(argv[5]);
  double nu=name=="near"?.007905729:name=="tuned"?.007945:name.substr(0,3)=="nem"?35./5631.:.004;
  Solver g(n,nu,1);
  initial(g,name);
  ofstream out(root+".csv"), states(root+".bin",ios::binary);
  out.exceptions(ios::badbit|ios::failbit); states.exceptions(ios::badbit|ios::failbit);
  out<<setprecision(17)<<"t,E,Z,Y,Yp,P,D,Pp,Dp,div,flux,tail,omega,p2,B2,H,C,Zh,Zv,dt_fraction";
  for(int j=0;j<S;j++) for(auto col:{"E","Z","F","Y","P","D","Fp","Yp"}) out<<","<<col<<j;
  out<<"\n";
  int steps=lround(T/dt),period=lround(save/dt);
  if(period<1 || steps%period || abs(steps*dt-T)>1e-10 || abs(period*dt-save)>1e-10) return 3;
  for(int j=0;j<=steps;j++) {
    auto s=g.measure(dt*j);
    double Dp=0,H=0,C0=0,Zv=0;
    array<double,S> D{},Yp{};
    for(size_t i=0;i<g.ks.size();i++) {
      auto &k=g.ks[i]; auto &u=g.u[i]; auto &f=g.f[i];
      double h=k.m*ip(u,u), p=2*nu*k.l*k.l*k.m*ip(u,f);
      D[k.band]+=nu*k.l*k.l*h; Dp+=p;
      Yp[k.band]+=k.m*k.l*(ip(f,f)+ip(u,g.dn[i])-nu*k.l*ip(u,f));
      H+=k.m*ip(u,curl(k,u)); C0+=sqrt(k.l)*h; Zv+=.5*k.l*k.m*norm(u[2]);
    }
    out<<dt*j<<","<<s.U/2<<","<<s.Z/2<<","<<s.Y/2<<","<<s.Ydot/2
       <<","<<s.P<<","<<s.D<<","<<s.Ydot/2+Dp<<","<<Dp<<","<<s.div<<","<<s.flux
       <<","<<s.tail<<","<<s.maxW<<","<<s.p2<<","<<s.B<<","<<H<<","<<C0<<","<<s.Z/2-Zv<<","<<Zv<<","<<dt/g.dt(1);
    for(int i=0;i<S;i++){
      auto &b=s.b[i];
      out<<","<<b.U/2<<","<<b.Z/2<<","<<b.F<<","<<b.Y/2<<","<<b.Y/2+D[i]<<","<<D[i]<<","<<b.Fdot<<","<<Yp[i];
    }
    out<<"\n";
    if(j%period==0) states.write((const char*)g.u.data(),sizeof(V)*g.u.size());
    if(j<steps){g.trial(dt);g.u.swap(g.tmp);}
  }
}
