// Symmetric tensors in xx, yy, zz, xy, xz, yz order. All products are local.
#include <cmath>
#include <algorithm>
#include <array>
using M=std::array<double,6>;
static inline double dot(const M&a,const M&b){
 return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]+2*(a[3]*b[3]+a[4]*b[4]+a[5]*b[5]);
}
static inline M get(const double*x,long p,long n){
 return {x[p],x[n+p],x[2*n+p],x[3*n+p],x[4*n+p],x[5*n+p]};
}
static inline M mul(const M&x,const M&y){
 return {x[0]*y[0]+x[3]*y[3]+x[4]*y[4],
         x[3]*y[3]+x[1]*y[1]+x[5]*y[5],
         x[4]*y[4]+x[5]*y[5]+x[2]*y[2],
         .5*((x[0]+x[1])*y[3]+(y[0]+y[1])*x[3]+x[4]*y[5]+y[4]*x[5]),
         .5*((x[0]+x[2])*y[4]+(y[0]+y[2])*x[4]+x[3]*y[5]+y[3]*x[5]),
         .5*((x[1]+x[2])*y[5]+(y[1]+y[2])*x[5]+x[3]*y[4]+y[3]*x[4])};
}
extern "C" void moments(long n,const double*s,const double*f,int count,double*out){
 // All Frechet derivatives on the same S. Near a repeated positive middle
 // eigenvalue mark directional C2 rates unresolved; do not select a vector.
 for(long p=0;p<n;p++){
  M a=get(s,p,n),aa=mul(a,a);
  double q=dot(a,a),h=std::sqrt(q),det=dot(a,aa)/3;
  double r=q>0?std::clamp(-3*std::sqrt(6.)*det/(q*h),-1.,1.):0.;
  double m=r>0?2*std::sqrt(q/6)*std::sin(std::asin(r)/3):0;
  bool tied=m>0 && 1-r<1e-10;
  out[0]+=q;out[1]+=q*h;out[2]+=det;out[3]+=m*m*m;out[4]+=tied;
  for(int j=0;j<6;j++)out[5+j]+=h*aa[j];
  for(int i=0;i<count;i++){
   double*b=out+11*(i+1);
   M z=get(f+6*n*i,p,n),az=mul(a,z);
   double c=dot(a,z),tr=z[0]+z[1]+z[2],d=dot(aa,z)-.5*q*tr;
   b[0]+=2*c;b[1]+=3*h*c;b[2]+=d;
   if(m>0 && !tied)
    b[3]+=3*m*m*(d+m*c+m*m*tr)/(3*m*m-q*.5);
   for(int j=0;j<6;j++)b[5+j]+=(h>0?c/h:0)*aa[j]+2*h*az[j];
  }
 }
}
extern "C" void gradient(long n,const double*s,const double*ds,const double*u,
                         double*adv,double*loss,double*diff){
 for(long p=0;p<n;p++){
  M a=get(s,p,n),b=get(ds,p,n);
  double h=std::sqrt(dot(a,a)),v=dot(a,b);
  loss[p]+=dot(b,b); diff[p]+=h>0?2*v*v/h:0;
  for(int j=0;j<6;j++)adv[p+n*j]-=u[p]*b[j];
 }
}
extern "C" void sources(long n,const double*s,const double*w,double*q,double*f){
 for(long p=0;p<n;p++){
  M a=get(s,p,n),b=mul(a,a);
  double x=w[p]/2,y=w[n+p]/2,z=w[2*n+p]/2;
  M c={y*y+z*z,x*x+z*z,x*x+y*y,-x*y,-x*z,-y*z};
  q[p]=dot(a,a)-2*(x*x+y*y+z*z);
  for(int j=0;j<6;j++){f[p+n*j]=-b[j];f[p+n*(j+6)]=c[j];}
 }
}
extern "C" void sample8(int n,int count,const double*x,const double*s,double*out){
 for(int p=0;p<count;p++){
  int idx[3][8]; double wt[3][8];
  for(int j=0;j<3;j++){
   double a=x[3*p+j]*n/(2*M_PI);
   a-=n*std::floor(a/n);
   int b=std::floor(a);
   for(int i=0;i<8;i++){
    idx[j][i]=(b+i-3+n)%n;
    double v=1;
    for(int k=0;k<8;k++) if(k!=i)v*=(a-b+3-k)/(i-k);
    wt[j][i]=v;
   }
  }
  for(int c=0;c<6;c++){
   double v=0;
   for(int i=0;i<8;i++)for(int j=0;j<8;j++){
    const double*a=s+((long(c)*n+idx[0][i])*n+idx[1][j])*n;
    double y=0;
    for(int k=0;k<8;k++)y+=wt[2][k]*a[idx[2][k]];
    v+=y*wt[0][i]*wt[1][j];
   }
   out[c*count+p]=v;
  }
 }
}
