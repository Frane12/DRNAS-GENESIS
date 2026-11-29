#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>
#include <algorithm>
using namespace std;
double ip(double x,int a){double r=1;while(a-->0)r*=x;return r;}
#include <sstream>
#include <set>
struct Term{int a,b,s;};
struct G{vector<Term> p; double k,w;};
array<double,3> pg(const G&m,double x,double y){array<double,3> r{};for(auto z:m.p){r[0]+=z.s*ip(x,z.a)*ip(y,z.b); if(z.a)r[1]+=z.s*z.a*ip(x,z.a-1)*ip(y,z.b); if(z.b)r[2]+=z.s*z.b*ip(x,z.a)*ip(y,z.b-1);}return r;}
using V=array<double,4>;
V deriv(const G&m,V z){auto p=pg(m,z[0],z[1]);return {z[2],z[3],-z[0]-2*m.k*p[0]*p[1],-m.w*m.w*z[1]-2*m.k*p[0]*p[2]};}
V vadd(V a,V b,double h){for(int i=0;i<4;i++)a[i]+=h*b[i];return a;}
double energy(const G&m,V z){auto p=pg(m,z[0],z[1]);return .5*(z[0]*z[0]+m.w*m.w*z[1]*z[1]+z[2]*z[2]+z[3]*z[3])+m.k*p[0]*p[0];}
struct R{V z; double peak, H0, ledger;};
R integrate(const G&m,double x,double y,int n,int method){V z{x,y,0,0};double h=20./n,h0=energy(m,z),peak=0,res=0; for(int i=0;i<=n;i++){double H=energy(m,z);if(!isfinite(H)||H>1e10)return {z,0,h0,INFINITY};res=max(res,abs(H-h0));peak=max(peak,.5*(z[3]*z[3]+m.w*m.w*z[1]*z[1]));if(i==n)break;if(method==0){auto a=deriv(m,z),b=deriv(m,vadd(z,a,h/2)),c=deriv(m,vadd(z,b,h/2)),d=deriv(m,vadd(z,c,h));for(int j=0;j<4;j++)z[j]+=h*(a[j]+2*b[j]+2*c[j]+d[j])/6;}else{double c1=1/(2-cbrt(2.)),c0=1-2*c1;for(double step:{c1*h,c0*h,c1*h}){auto a=deriv(m,z);z[2]+=step*a[2]/2;z[3]+=step*a[3]/2;z[0]+=step*z[2];z[1]+=step*z[3];a=deriv(m,z);z[2]+=step*a[2]/2;z[3]+=step*a[3]/2;}}}return {z,peak,h0,res};}
double diff(R a,R b){double d=abs(a.peak-b.peak);for(int i=0;i<4;i++)d=max(d,abs(a.z[i]-b.z[i]));return d;}
string terms(const G&m){ostringstream s;for(auto z:m.p)s<<z.a<<':'<<z.b<<':'<<z.s<<';';return s.str();}
void printR(ostream&o,R r){o<<r.H0<<','<<r.peak<<','<<r.ledger;for(double x:r.z)o<<','<<x;}
struct Job{string kind,id;G m;double x,y;};
int main(){cout<<setprecision(17);ifstream in("jobs.tsv");vector<Job> jobs; string kind,id;int a,b,c,d,s;double k,w,x,y;while(in>>kind>>id>>a>>b>>c>>d>>s>>k>>w>>x>>y)jobs.push_back({kind,id,{{{a,b,1},{c,d,s}},k,w},x,y});
vector<pair<int,int>> mons;for(int deg:{2,3})for(int a=0;a<=deg;a++)mons.push_back({a,deg-a});ofstream gen("generated.csv");gen<<setprecision(17)<<"id,terms,k,w,H0,peak,ledger,xf,yf,vxf,vyf\n";vector<pair<double,Job>> ranked;double basebest=0;{ifstream old("search.csv");string line;getline(old,line);while(getline(old,line)){replace(line.begin(),line.end(),',',' ');istringstream ss(line);vector<double> v;double t;while(ss>>t)v.push_back(t);if(v.size()==26&&v[15]>0)basebest=max(basebest,v[16]/v[15]);}}cout<<"Previous nominal best "<<basebest<<"; expansion threshold 0.9\n";int gid=0;if(basebest<.9)for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)for(int l=j+1;l<7;l++)for(int s1:{-1,1})for(int s2:{-1,1})for(double k:{.125,.5,1.})for(double w:{.5,1.,1.5,2.}){G m{{{mons[i].first,mons[i].second,1},{mons[j].first,mons[j].second,s1},{mons[l].first,mons[l].second,s2}},k,w};auto r=integrate(m,1,0,2000,0);string id=to_string(gid++);gen<<id<<','<<terms(m)<<','<<k<<','<<w<<',';printR(gen,r);gen<<'\n';if(isfinite(r.ledger)&&r.ledger<1e-4&&r.peak<=r.H0+1e-5)ranked.push_back({r.peak/r.H0,{"new",id,m,1,0}});}
sort(ranked.begin(),ranked.end(),[](auto&a,auto&b){if(a.first!=b.first)return a.first>b.first;return stoi(a.second.id)<stoi(b.second.id);});for(int i=0;i<min(12,(int)ranked.size());i++)jobs.push_back(ranked[i].second);
ofstream trace("policy_trace.csv"),out("resolved.csv");trace<<setprecision(17)<<"kind,id,x0,y0,method,n,delta,ledger,decision\n";out<<setprecision(17)<<"kind,id,terms,k,w,x0,y0,method,n,delta,status,H0,peak,ledger,xf,yf,vxf,vyf\n";
for(auto j:jobs){int n=1000,method=0;double score=INFINITY;for(int m=0;m<2;m++){auto a=integrate(j.m,j.x,j.y,n,m),b=integrate(j.m,j.x,j.y,2*n,m);double d=diff(a,b),sc=max(d/2e-6,b.ledger/1e-8);trace<<j.kind<<','<<j.id<<','<<j.x<<','<<j.y<<','<<m<<','<<2*n<<','<<d<<','<<b.ledger<<",PROBE\n";if(sc<score){score=sc;method=m;}}R prev=integrate(j.m,j.x,j.y,n,method),r=prev;double delta=INFINITY;string status="UNKNOWN";int used=n;for(int iter=0;iter<9;iter++){n*=2;r=integrate(j.m,j.x,j.y,n,method);delta=diff(prev,r);used=n;bool ok=isfinite(r.ledger)&&delta<2e-6&&r.ledger<1e-8;trace<<j.kind<<','<<j.id<<','<<j.x<<','<<j.y<<','<<method<<','<<n<<','<<delta<<','<<r.ledger<<','<<(ok?"ACCEPT":"REFINE")<<'\n';if(ok){status="CANDIDATE";break;}prev=r;}out<<j.kind<<','<<j.id<<','<<terms(j.m)<<','<<j.m.k<<','<<j.m.w<<','<<j.x<<','<<j.y<<','<<method<<','<<used<<','<<delta<<','<<status<<',';printR(out,r);out<<'\n';}
cout<<"Generated "<<gid<<"; eligible "<<ranked.size()<<"; adaptive jobs "<<jobs.size()<<'\n';}
