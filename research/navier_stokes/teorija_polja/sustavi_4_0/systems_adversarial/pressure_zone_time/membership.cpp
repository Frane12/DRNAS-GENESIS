#include "flow.hpp"
#include <map>
#include <filesystem>
#include <iostream>
using namespace drnas;
using DVec=vector<double>;
static DVec inv_modes(Solver &s,const vector<C>& h){
 DVec out(s.nn);fill(s.buf.begin(),s.buf.end(),C{});
 for(size_t j=0;j<s.ks.size();j++)s.buf[s.ks[j].j]=h[j];
 pocketfft::c2r(s.shape,s.cs,s.rs,s.axes,false,s.buf.data(),out.data(),1.,s.T);
 return out;
}
static DVec add_scaled(const DVec&a,const DVec&b,double h){DVec r(a.size());for(size_t i=0;i<a.size();i++)r[i]=a[i]+h*b[i];return r;}
static double minmod(double a,double b){return a*b>0?(a>0?min(a,b):max(a,b)):0.;}
int main(int argc,char**argv){
 if(argc!=7)return 2;
 string dir=argv[1],in=argv[2];int n=atoi(argv[3]),div=atoi(argv[4]);double nu=atof(argv[5]),end=atof(argv[6]);
 std::filesystem::create_directories(dir);Solver s(n,nu,2);
 std::map<array<int,3>,V> modes;ifstream ifs(in);int x,y,z;double a,b,c,d,e,f;
 while(ifs>>x>>y>>z>>a>>b>>c>>d>>e>>f)modes[{x,y,z}]={C(a,b),C(c,d),C(e,f)};
 if(modes.empty())return 3;
 for(size_t j=0;j<s.ks.size();j++){auto k=s.ks[j];auto it=modes.find({k.x,k.y,k.z});if(it!=modes.end())s.u[j]=it->second;project(k,s.u[j]);}
 const double hgrid=2*pi/n,fac=1./s.nn;
 vector<array<int,3>> ahead(s.nn),behind(s.nn);
 for(int zz=0,i=0;zz<n;zz++)for(int yy=0;yy<n;yy++)for(int xx=0;xx<n;xx++,i++){
  ahead[i]={ (zz*n+yy)*n+(xx+1)%n, (zz*n+(yy+1)%n)*n+xx, (((zz+1)%n)*n+yy)*n+xx};
  behind[i]={ (zz*n+yy)*n+(xx+n-1)%n, (zz*n+(yy+n-1)%n)*n+xx, (((zz+n-1)%n)*n+yy)*n+xx};
 }
 auto sinc=[](double t){return t==0?1.:sin(t)/t;};
 vector<array<C,3>> facefactor(s.ks.size());
 for(size_t j=0;j<s.ks.size();j++){auto k=s.ks[j];int kk[3]={k.x,k.y,k.z};for(int c=0;c<3;c++){double th=kk[c]*hgrid/2;facefactor[j][c]=exp(I*th)*sinc(kk[(c+1)%3]*hgrid/2)*sinc(kk[(c+2)%3]*hgrid/2);}}
 auto faces=[&](const Field&v){
  Space ff;vector<C> h(s.ks.size());for(int c=0;c<3;c++){for(size_t j=0;j<s.ks.size();j++)h[j]=v[j][c]*facefactor[j][c];ff[c]=inv_modes(s,h);}return ff;
 };
 auto adv=[&](const DVec&chi,const Space&ff,bool mm,double dt,double &max_cfl,double &max_div){
  DVec r(s.nn,0.),fl(s.nn);
  for(int c=0;c<3;c++){
   for(int i=0;i<s.nn;i++){int j=ahead[i][c],m=behind[i][c];double v=ff[c][i],l=chi[i],q=chi[j];
    if(mm){l+=.5*minmod(chi[i]-chi[m],chi[j]-chi[i]);q-=.5*minmod(chi[j]-chi[i],chi[ahead[j][c]]-chi[j]);}
    fl[i]=max(v,0.)*l+min(v,0.)*q;}
   for(int i=0;i<s.nn;i++)r[i]-=(fl[i]-fl[behind[i][c]])/hgrid;
  }
  for(int i=0;i<s.nn;i++){double dv=0,cv=0;for(int c=0;c<3;c++){double f=ff[c][i],b=ff[c][behind[i][c]];dv+=(f-b)/hgrid;cv+=max(f,0.)+max(-b,0.);}max_div=max(max_div,abs(dv));max_cfl=max(max_cfl,dt*cv/hgrid);}
  return r;
 };
 DVec matup,matmm;double cfl=0,divface=0;
 auto adv_both=[&](double dt,const Field&u,const Field&du,const Field&k2){
  // Use exact same native SSPRK3 stage fields (never interpolated or independently evolved velocity).
  Field v1(u.size()),v2(u.size());
  for(size_t j=0;j<u.size();j++)for(int c=0;c<3;c++){v1[j][c]=u[j][c]+dt*du[j][c];v2[j][c]=u[j][c]+.25*dt*(du[j][c]+k2[j][c]);}
  Space ff=faces(u);DVec up1=add_scaled(matup,adv(matup,ff,false,dt,cfl,divface),dt),mm1=add_scaled(matmm,adv(matmm,ff,true,dt,cfl,divface),dt);
  ff=faces(v1);DVec up2=add_scaled(up1,adv(up1,ff,false,dt,cfl,divface),dt),mm2=add_scaled(mm1,adv(mm1,ff,true,dt,cfl,divface),dt);
  for(int i=0;i<s.nn;i++){up2[i]=.75*matup[i]+.25*up2[i];mm2[i]=.75*matmm[i]+.25*mm2[i];}
  ff=faces(v2);auto up3=add_scaled(up2,adv(up2,ff,false,dt,cfl,divface),dt),mm3=add_scaled(mm2,adv(mm2,ff,true,dt,cfl,divface),dt);
  for(int i=0;i<s.nn;i++){matup[i]=(matup[i]+2*up3[i])/3;matmm[i]=(matmm[i]+2*mm3[i])/3;}
 };
 auto psi=[&](const DVec &chi){
  vector<C> accum(s.ks.size(),C{});
  for(int a=0;a<3;a++)for(int b=a;b<3;b++){
   for(int i=0;i<s.nn;i++)s.raw[i]=chi[i]*s.W[a][i]*s.W[b][i];
   s.fft(s.raw);
   for(size_t j=0;j<s.ks.size();j++){auto k=s.ks[j];if(!k.l)continue;int kk[3]={k.x,k.y,k.z};double m=double(kk[a])*kk[b]/k.l-(a==b?1./3:0.);accum[j]+=(a==b?1.:2.)*m*s.buf[k.j];}
  }
  return inv_modes(s,accum);
 };
 ofstream o(dir+"/membership.csv");o<<setprecision(17)<<"step,t,Z,P,D,Y,Ydot,label,group,volume,Z_share,iso,dev,pressure\n";
 double t=0;int step=0;
 while(true){
  Sample a=s.measure(t);double Y=a.P-a.D,Yd=a.Ydot/2;
  DVec dyn(s.nn),wsq(s.nn),dev(s.nn,0.),iso(s.nn,0.);double peak=0;
  for(int i=0;i<s.nn;i++){wsq[i]=s.W[0][i]*s.W[0][i]+s.W[1][i]*s.W[1][i]+s.W[2][i]*s.W[2][i];peak=max(peak,wsq[i]);}
  for(int i=0;i<s.nn;i++)dyn[i]=(wsq[i]>=.25*peak);
  if(!step){matup=dyn;matmm=dyn;}
  vector<C> h(s.ks.size());
  for(size_t j=0;j<s.ks.size();j++)h[j]=s.pk[j]*s.ks[j].l;
  DVec q=inv_modes(s,h);
  for(int i=0;i<s.nn;i++)iso[i]=q[i]*wsq[i]/3;
  for(int c=0;c<3;c++)for(int d=c;d<3;d++){
   for(size_t j=0;j<s.ks.size();j++){auto k=s.ks[j];int kk[3]={k.x,k.y,k.z};h[j]=s.pk[j]*(double(kk[c])*kk[d]-(c==d?k.l/3.:0.));}
   DVec H=inv_modes(s,h);
   for(int i=0;i<s.nn;i++)dev[i]+=(c==d?1.:2.)*s.W[c][i]*s.W[d][i]*H[i];
  }
  for(auto pr:vector<pair<string,const DVec*>>{{"material_upwind",&matup},{"material_minmod",&matmm}}){
   auto &m=*pr.second;const char*names[4]={"both","dynamic_only","material_only","neither"};double v[4]{},z[4]{},p[4]{},d[4]{};
   for(int i=0;i<s.nn;i++){double c=dyn[i],b=m[i],w[4]={c*b,c*(1-b),(1-c)*b,(1-c)*(1-b)};
    for(int j=0;j<4;j++){v[j]+=w[j];z[j]+=w[j]*wsq[i];p[j]+=w[j]*iso[i];d[j]+=w[j]*dev[i];}}
   for(int j=0;j<4;j++)o<<step<<","<<t<<","<<a.Z/2<<","<<a.P<<","<<a.D<<","<<Y<<","<<Yd<<","<<pr.first<<","<<names[j]<<","<<v[j]*fac<<","<<z[j]*fac/a.Z<<","<<p[j]*fac<<","<<d[j]*fac<<","<<(p[j]+d[j])*fac<<"\n";
  }
  o.flush();
  if(t>=end-1e-14||a.tail>0.005)break;
  double hstep=min(end-t,s.dt(div));s.trial(hstep);adv_both(hstep,s.u,s.f,s.k2);s.u.swap(s.tmp);t+=hstep;step++;
 }
}
