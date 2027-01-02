// Replay K5 second interval from the saved first hit. DYAD supplies the same RHS.
#include "dyad_stage.h"
using D=double;
D dot(C a,C b){return (a*std::conj(b)).real();}
int main(int argc,char**argv){
 if(argc!=3)return 2;
 Sim g(96,.0001,2);
 size_t F=g.F;
 Vec a(3*F),tmp(a.size()),sum(a.size()),r(a.size()),end(a.size()),pot(F);
 std::vector<D> empty;
 auto read=[&](const char*path,Vec&v){
  std::ifstream f(path,std::ios::binary);
  f.seekg(8);D t;f.read((char*)&t,8);f.read((char*)v.data(),v.size()*sizeof(C));
  if(!f)exit(3);
  return t;
 };
 D t=read(argv[1],a),last=read(argv[2],end),next=.275;
 while(t<last-1.e-12){
  D h=std::min({.005,next-t,last-t});
  if(h<1.e-12){next+=.025;continue;}
  tmp=a;
  for(int s=0;s<4;s++){
   g.rhs(tmp,r,empty,empty);
   for(size_t i=0;i<g.V;i++){
    auto u=[&](int j){return g.u[j][i];};
    g.w[0][i]=.5*(u(0)*u(0)+u(1)*u(1)+u(2)*u(2));
   }
   g.forward(g.w[0].data(),pot.data());
   D b=s==0||s==3?1.:2.;
   for(size_t i=0;i<a.size();i++)sum[i]=(s?sum[i]:C(0))+b*r[i];
   long double m[4][3][3]={};
   for(size_t i=0;i<F;i++)if(g.mask[i]){
    D k[3]={D(g.kx[i]),D(g.ky[i]),D(g.kz[i])},w=k[2]?2:1;
    C u[3],curl[3],du[3];
    for(int j=0;j<3;j++){u[j]=tmp[j*F+i];du[j]=h/6.*sum[j*F+i];}
    for(int j=0;j<3;j++)curl[j]=k[(j+1)%3]*u[(j+2)%3]-k[(j+2)%3]*u[(j+1)%3];
    for(int j=0;j<3;j++)for(int l=0;l<3;l++){
     D g2=std::norm(u[0])+std::norm(u[1])+std::norm(u[2]);
     m[0][j][l]+=w*k[j]*k[l]*g2;
     m[1][j][l]+=w*dot(curl[j],curl[l]);
     // -grad p = -grad(p+|u|²/2)+grad(|u|²/2).
     m[2][j][l]+=w*dot(u[j],k[l]*(C(0,1)*pot[i]-g.bernoulli[i]));
     m[3][j][l]+=w*((s==3?.5*dot(du[j],du[l]):0.)-h*b/6.*dot(u[j]-a[j*F+i],r[l*F+i]));
    }
   }
   printf("%.17g %.17g %d",t,h,s);
   for(auto&v:m)for(int j=0;j<3;j++)for(int l=0;l<3;l++)printf(" %.17Lg",(v[j][l]+v[l][j])/2);
   puts("");
   if(s<3)for(size_t i=0;i<a.size();i++)tmp[i]=a[i]+(s==2?h:.5*h)*r[i];
  }
  for(size_t i=0;i<a.size();i++)a[i]+=h/6.*sum[i];
  t+=h;
  if(t>next-1.e-10)next+=.025;
 }
 D err=0;
 for(size_t i=0;i<a.size();i++)err=std::max(err,std::abs(a[i]-end[i]));
 fprintf(stderr,"%.17g\n",err);
 return err>1.e-11;
}
