#include "records.hpp"
using namespace drnas;
int main(int argc,char**argv){
 if(argc!=7)return 2;
 int n=atoi(argv[2]),div=atoi(argv[3]),scene=atoi(argv[4]);double nu=atof(argv[5]),end=atof(argv[6]);
 Episode ep(argv[1],n,scene,nu,div,end,2);auto &s=ep.a;
 // 16 fixed shifts plus gradient aggregate (enstrophy/2).
 vector<array<int,4>> specs;for(int d:{32,16,8,4})for(int a=0;a<4;a++){array<int,4>x{d,0,0,0};if(a<3)x[a+1]=1;else x[1]=x[2]=x[3]=1;specs.push_back(x);}specs.push_back({0,0,0,0});
 vector<vector<double>> fac(specs.size(),vector<double>(s.ks.size()));
 for(size_t j=0;j<specs.size();j++)for(size_t k=0;k<s.ks.size();k++){auto z=specs[j];auto m=s.ks[k];fac[j][k]=z[0]?4*pow(sin(pi*(z[1]*m.x+z[2]*m.y+z[3]*m.z)/z[0]),2):m.l;}
 ofstream o(string(argv[1])+"/turn.csv");o<<setprecision(17)<<"step,t,id,E,Y,F,D,Ft_direct,Ft_feedback,minus_Dt,Yt\n";
 auto m=[&](){
  auto &a=ep.samples.back();size_t k0=ep.samples.size()-1;
  for(size_t j=0;j<specs.size();j++){
   double E=0,Y=0,F=0,D=0,A=0,B=0,C0=0;
   for(size_t k=0;k<s.ks.size();k++){
    auto l=s.ks[k];double w=l.m*fac[j][k];V N;for(int c=0;c<3;c++)N[c]=s.f[k][c]+nu*l.l*s.u[k][c];
    double U=ip(s.u[k],s.u[k]),f=ip(s.u[k],s.f[k]);
    E+=w*U/2;Y+=w*f;F+=w*ip(s.u[k],N);D+=w*nu*l.l*U;
    A+=w*ip(s.f[k],N);B+=w*ip(s.u[k],s.dn[k]);C0-=2*nu*w*l.l*f;
   }
   o<<k0<<","<<a.t<<","<<j<<","<<E<<","<<Y<<","<<F<<","<<D<<","<<A<<","<<B<<","<<C0<<","<<A+B+C0<<"\n";
  }
  o.flush();
 };
 m();while(!ep.done()){ep.step();m();}ep.finish();
}
