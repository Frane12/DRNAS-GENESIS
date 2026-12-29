#include "records.hpp"
#include <iostream>
using namespace drnas;
struct Shift{int a[3]; int den;};
int main(int argc,char**argv){
 if(argc!=7)return 2;
 int n=atoi(argv[2]), div=atoi(argv[3]), scene=atoi(argv[4]);
 double nu=atof(argv[5]), end=atof(argv[6]);
 Episode ep(argv[1],n,scene,nu,div,end,2);
 auto &s=ep.a;
 vector<Shift> sh;
 for(int d:{32,16,8,4})for(int a=0;a<4;a++){
  Shift z{{0,0,0},d};if(a<3)z.a[a]=1;else z.a[0]=z.a[1]=z.a[2]=1;
  sh.push_back(z);
 }
 vector<vector<double>> fac(sh.size(),vector<double>(s.ks.size()));
 for(size_t j=0;j<sh.size();j++)for(size_t k=0;k<s.ks.size();k++){
  auto &z=sh[j];auto &m=s.ks[k];
  double th=2*pi*(z.a[0]*m.x+z.a[1]*m.y+z.a[2]*m.z)/z.den;
  fac[j][k]=4*pow(sin(th/2),2);
 }
 ofstream o(string(argv[1])+"/shift.csv");o<<setprecision(17);
 o<<"step,t,Z,U,record,den,axis,r2,Ee,De,W,Em,Dm,Edot,Mdot,physical_W,actual_E_identity\n";
 Space vel;for(auto &a:vel)a.resize(s.nn);
 array<vector<double>,9> grad;for(auto &a:grad)a.resize(s.nn);
 auto measure=[&](){
  int step=ep.samples.size()-1;auto &a=ep.samples.back();
  bool direct=step%16==0||step==0||ep.done()||(ep.hits.back()==size_t(step));
  if(direct){
   // independently reconstruct velocity and all gradients from same Fourier state.
   for(int i=0;i<3;i++){
    fill(s.buf.begin(),s.buf.end(),C{});
    for(size_t k=0;k<s.ks.size();k++)s.buf[s.ks[k].j]=s.u[k][i];
    pocketfft::c2r(s.shape,s.cs,s.rs,s.axes,false,s.buf.data(),vel[i].data(),1.,s.T);
    for(int j=0;j<3;j++){
     fill(s.buf.begin(),s.buf.end(),C{});
     for(size_t k=0;k<s.ks.size();k++){auto &m=s.ks[k];int f[3]={m.x,m.y,m.z};s.buf[m.j]=I*double(f[j])*s.u[k][i];}
     pocketfft::c2r(s.shape,s.cs,s.rs,s.axes,false,s.buf.data(),grad[3*i+j].data(),1.,s.T);
    }
   }
  }
  for(size_t j=0;j<sh.size();j++){
   double Ee=0,De=0,W=0,Em=0,Dm=0,Edot=0,Mdot=0;
   auto &z=sh[j];double r2=pow(2*pi/z.den,2)*(z.a[0]+z.a[1]+z.a[2]);
   for(size_t k=0;k<s.ks.size();k++){
    auto &m=s.ks[k];double w=fac[j][k],v=1-w/4,U=m.m*ip(s.u[k],s.u[k]),F=m.m*ip(s.u[k],s.f[k]);
    double N=F+nu*m.l*U;
    Ee+=w*U/2;De+=nu*m.l*w*U;W-=w*N;
    Em+=v*U/2;Dm+=nu*m.l*v*U;Edot+=w*F;Mdot+=v*F;
   }
   o<<step<<","<<a.t<<","<<a.Z<<","<<a.U<<","<<ep.records<<","<<z.den<<","<<j%4<<","<<r2<<","<<Ee<<","<<De<<","<<W<<","<<Em<<","<<Dm<<","<<Edot<<","<<Mdot<<",";
   if(direct && n%z.den==0){
    double wp=0;
    for(int zz=0,k=0;zz<n;zz++)for(int yy=0;yy<n;yy++)for(int xx=0;xx<n;xx++,k++){
     int l=((zz+z.a[2]*(n/z.den))%n*n+(yy+z.a[1]*(n/z.den))%n)*n+(xx+z.a[0]*(n/z.den))%n;
     double e[3];for(int c=0;c<3;c++)e[c]=vel[c][l]-vel[c][k];
     for(int c=0;c<3;c++)for(int d=0;d<3;d++)wp+=e[c]*e[d]*(grad[3*c+d][l]+grad[3*c+d][k])*.5;
    }
    o<<wp/s.nn;
   }
   o<<","<<Em+Ee/4-a.U/2<<"\n";
  }
  o.flush();
 };
 measure();while(!ep.done()){ep.step();measure();}ep.finish();
}
