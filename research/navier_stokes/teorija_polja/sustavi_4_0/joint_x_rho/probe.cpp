#include "records.hpp"
#include <iostream>
using namespace drnas;
int main(int argc,char **argv){
 if(argc!=4)return 2;
 Episode e(argv[1],atoi(argv[2]),0,.004,atoi(argv[3]),4,3);
 Field a=e.a.u,x;
 double tm=0,Zm=0,Acenter=0; bool mid=false;
 std::ofstream out(std::string(argv[1])+"/joint_curve.csv"); out<<std::setprecision(17);
 out<<"t,A,delta,Lambda,X2,X2prime,band,J,Jprime,rho,rhoprime,product,productprime,reference_identity\n";
 while(!e.done()){
  e.step(); auto s=e.samples.back();
  if(!mid && e.records==1){x=e.a.u;tm=s.t;Zm=s.Z;Acenter=e.reverse;mid=true;}
  if(!mid || s.t<=tm)continue;
  double h=s.t-tm,D=tm,vol=8*pi*pi*pi,delta=e.reverse/(e.a.nu*Zm);
  double Hs=pow(vol*Zm,2)*h/pow(e.a.nu,3),cut=vol*Zm/pow(e.a.nu,2)*pow(delta/pow(Hs,3),.2);
  double dsq=0,low=0; std::array<double,7> J{},Jp{},Jdiff{};
  for(size_t j=0;j<e.a.ks.size();j++){
   auto k=e.a.ks[j]; if(k.l==0)continue;
   double lam=e.a.nu*k.l, p=exp(-lam*h),pg=exp(-lam*(D+h)),pa=exp(-lam*D);
   double w=2*lam/(-expm1(-2*lam*h)),wg=2*lam/(-expm1(-2*lam*(D+h))),wa=2*lam/(-expm1(-2*lam*D));
   double ac=exp(-lam*D)*(-expm1(-2*lam*h))/(-expm1(-2*lam*(D+h)));
   double bc=exp(-lam*h)*(-expm1(-2*lam*D))/(-expm1(-2*lam*(D+h)));
   double fac=lam/tanh(lam*D)+lam/tanh(lam*h);
   V eta{},d{},dg{},da{},R{},Rm{},Rs{};
   for(int c=0;c<3;c++){
     eta[c]=x[j][c]-ac*a[j][c]-bc*e.a.u[j][c];
     d[c]=x[j][c]-p*e.a.u[j][c];dg[c]=a[j][c]-pg*e.a.u[j][c];da[c]=a[j][c]-pa*x[j][c];
     R[c]=e.a.f[j][c]-lam*e.a.u[j][c];Rm[c]=R[c]+p*w*d[c];Rs[c]=R[c]+pg*wg*dg[c];
   }
   double jv=k.m*fac*ip(eta,eta),jp=k.m*(ip(Rs,Rs)-ip(Rm,Rm)),jd=k.m*(wa*ip(da,da)+w*ip(d,d)-wg*ip(dg,dg));
   double U=k.m*ip(x[j],x[j])*min(1.,k.l/(cut*cut)); dsq+=U;
   if(k.l<cut*cut)low+=U;
   auto add=[&](int i){J[i]+=jv;Jp[i]+=jp;Jdiff[i]+=jd;};
   add(0);
   if(k.l>1 && k.l<=64)add(1);
   if(k.l>4 && k.l<=64)add(2);
   if(k.l>16 && k.l<=64)add(3);
   if(k.l>64 && k.l<=256)add(4);
   if(k.l>256)add(5);
   if(k.l<=1)add(6);
  }
  double X2=delta/(e.a.nu*Zm*h)*dsq, f=low/dsq;
  double Xp=X2*((1-.4*f)*s.R/e.reverse+(-1+1.2*f)/h);
  for(int i=0;i<7;i++){
   double rho=J[i]/e.reverse,rp=(Jp[i]-rho*s.R)/e.reverse;
   out<<s.t<<","<<e.reverse<<","<<delta<<","<<cut<<","<<X2<<","<<Xp<<","<<i<<","<<J[i]<<","<<Jp[i]<<","<<rho<<","<<rp<<","<<rho*X2<<","<<rp*X2+rho*Xp<<","<<Jdiff[i]-J[i]<<"\n";
  }
  if(e.records>=2)break; // two complete doublings; no later state used
 }
 out.close();
 // Finish records after reaching second crossing (no claim of full target completion).
 e.finish();
}
