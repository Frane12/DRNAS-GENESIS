#include "flow.hpp"
#include <map>
#include <filesystem>
#include <iostream>
using namespace drnas;
int main(int argc,char**argv){
 if(argc!=7)return 2;
 string dir=argv[1],in=argv[2];int n=atoi(argv[3]),div=atoi(argv[4]);double nu=atof(argv[5]),end=atof(argv[6]);
 std::filesystem::create_directories(dir);
 Solver s(n,nu,2);
 std::map<array<int,3>,V> modes;
 ifstream ifs(in);int x,y,z;double a,b,c,d,e,f;
 while(ifs>>x>>y>>z>>a>>b>>c>>d>>e>>f)modes[{x,y,z}]={C(a,b),C(c,d),C(e,f)};
 if(modes.empty())return 3;
 for(size_t j=0;j<s.ks.size();j++){auto k=s.ks[j];auto it=modes.find({k.x,k.y,k.z});if(it!=modes.end())s.u[j]=it->second;project(k,s.u[j]);}
 ofstream o(dir+"/history.csv");o<<setprecision(17)<<"step,t,E,Z,P,D,Y,Pdot,Ddot,Ydot,Dddot,prms,prms_dot,k2,tail,div,omega_max,energy_residual,Pdot_pressure,Pdot_visc,Pdot_conv_cut,Pdot_pressure_iso,Pdot_pressure_dev\n";
 ofstream params(dir+"/parameters.txt");params<<setprecision(17)<<"N="<<n<<"\nK="<<s.K<<"\nnu="<<nu<<"\n";
 ofstream fields(dir+"/fields.csv");fields<<setprecision(17)<<"file,k,t,Z\n";
 auto save=[&](string name,int step,double t,const Sample& a){
   ofstream out(dir+"/"+name,ios::binary);
   for(size_t j=0;j<s.ks.size();j++){for(int i=0;i<4;i++){C v=i<3?s.u[j][i]:s.pk[j];double v1=v.real(),v2=v.imag();out.write((char*)&v1,8);out.write((char*)&v2,8);}}
   fields<<name<<","<<step<<","<<t<<","<<a.Z<<"\n";fields.flush();
 };
 double t=0,Z0=0;int step=0;
 int interval=0;
 double prevYd=0,prevY=0,prevRdot=0;bool have=false;int turn=0;
 while(true){
  Sample a=s.measure(t);if(step==0)Z0=a.Z;
  double Pdot=0,Ddot=0,Dddot=0,prm2=0,dp2=0,Er=0;
  // Actual pressure derivative from all three positions in DN; recompute before projection.
  vector<C> pkdot(s.ks.size(),C{});
  for(int i=0;i<3;i++){int j=(i+1)%3,k=(i+2)%3;
   for(int l=0;l<s.nn;l++)s.raw[l]=s.A[j][l]*s.W[k][l]-s.A[k][l]*s.W[j][l]+s.U[j][l]*s.B[k][l]-s.U[k][l]*s.B[j][l];
   s.fft(s.raw);
   for(size_t l=0;l<s.ks.size();l++){auto m=s.ks[l];int kk[3]={m.x,m.y,m.z};if(m.l)pkdot[l]+=-I*double(kk[i])*s.buf[m.j]/m.l;}
  }
  for(int l=0;l<s.nn;l++)s.raw[l]=s.A[0][l]*s.U[0][l]+s.A[1][l]*s.U[1][l]+s.A[2][l]*s.U[2][l];
  s.fft(s.raw);
  for(size_t l=0;l<s.ks.size();l++){
   auto k=s.ks[l];V N,j;
   for(int c=0;c<3;c++){N[c]=s.f[l][c]+nu*k.l*s.u[l][c];j[c]=s.dn[l][c]-nu*k.l*s.f[l][c];}
   Pdot+=k.m*k.l*(ip(s.f[l],N)+ip(s.u[l],s.dn[l]));
   Ddot+=2*nu*k.m*k.l*k.l*ip(s.u[l],s.f[l]);
   Dddot+=2*nu*k.m*k.l*k.l*(ip(s.f[l],s.f[l])+ip(s.u[l],j));
   Er+=k.m*(ip(s.u[l],s.f[l])+nu*k.l*ip(s.u[l],s.u[l]));
   if(k.l)pkdot[l]-=s.buf[k.j];
   prm2+=k.m*norm(s.pk[l]);dp2+=k.m*real(conj(s.pk[l])*pkdot[l]);
  }
  // Exact native cubic directional contributions to Pdot. For pressure, gradient has
  // zero curl, and changes only the strain: -<omega,H(p_K)omega>.
  double Ppressure=0,Pvisc=0,Piso=0;
  for(int i=0;i<3;i++)for(int j=i;j<3;j++){
   for(int l=0;l<s.nn;l++)s.raw[l]=s.W[i][l]*s.W[j][l];
   s.fft(s.raw);
   for(size_t l=0;l<s.ks.size();l++){auto k=s.ks[l];int kk[3]={k.x,k.y,k.z};Ppressure+=(i==j?1.:2.)*k.m*double(kk[i])*double(kk[j])*real(conj(s.pk[l])*s.buf[k.j]);if(i==j)Piso+=k.m*k.l*real(conj(s.pk[l])*s.buf[k.j])/3.;}
  }
  Field visc(s.ks.size());
  for(size_t l=0;l<s.ks.size();l++){
   auto k=s.ks[l];V N;
   for(int c=0;c<3;c++){visc[l][c]=-nu*k.l*s.u[l][c];N[c]=s.f[l][c]+nu*k.l*s.u[l][c];}
   Pvisc+=k.m*k.l*ip(visc[l],N);
  }
  s.physical(visc,s.A,s.B);
  for(int i=0;i<3;i++){int j=(i+1)%3,k=(i+2)%3;
   for(int l=0;l<s.nn;l++)s.raw[l]=s.A[j][l]*s.W[k][l]-s.A[k][l]*s.W[j][l]+s.U[j][l]*s.B[k][l]-s.U[k][l]*s.B[j][l];
   s.fft(s.raw);
   for(size_t l=0;l<s.ks.size();l++){auto m=s.ks[l];Pvisc+=m.m*m.l*real(conj(s.u[l][i])*s.buf[m.j]);}
  }
  double Pconv=Pdot-Ppressure-Pvisc;
  double Y=a.P-a.D,Yd=Pdot-Ddot,Rdot=Pdot*a.D-a.P*Ddot;
  o<<step<<","<<t<<","<<a.U/2<<","<<a.Z/2<<","<<a.P<<","<<a.D<<","<<Y<<","<<Pdot<<","<<Ddot<<","<<Yd<<","<<Dddot<<","<<sqrt(prm2)<<","<<(prm2>0?dp2/sqrt(prm2):0)<<","<<a.D/(nu*a.Z)<<","<<a.tail<<","<<a.div<<","<<a.maxW<<","<<Er<<","<<Ppressure<<","<<Pvisc<<","<<Pconv<<","<<Piso<<","<<(Ppressure-Piso)<<"\n";o.flush();
  if(!step)save("initial.f64",step,t,a);
  if(a.Z>=ldexp(Z0,interval+1)){interval++;save("record_"+to_string(interval)+".f64",step,t,a);}
  if(have&&((prevYd>0&&Yd<=0)||(prevY>0&&Y<=0)||(prevRdot>0&&Rdot<=0)))save("transition_"+to_string(++turn)+".f64",step,t,a);
  have=true;prevYd=Yd;prevY=Y;prevRdot=Rdot;
  // Simulation stops at requested horizon OR tail warning: retain first failure.
  if(t>=end-1e-14||a.tail>0.005){save("end.f64",step,t,a);break;}
  double h=min(end-t,s.dt(div));s.trial(h);s.u.swap(s.tmp);t+=h;step++;
 }
}
