// Independent RUP/model replay for the exact FIELD-NATIVE01 archive.
// Usage: g++ -O3 -std=c++17 audit_native.cpp -o audit_native
// ./audit_native path/to/case_without_extension
// Scope: <=63 variables, one clause per line, no deletion lines.
#include <bits/stdc++.h>
using namespace std; using U=uint64_t;
struct C{U p=0,n=0;};
C parse(string line){istringstream s(line);int x;C c;while(s>>x&&x){if(abs(x)>63)throw runtime_error("variable range");if(x>0)c.p|=1ULL<<(x-1);else c.n|=1ULL<<(-x-1);}return c;}
bool rup(const vector<C>& cs,C c){U t=c.n,f=c.p;if(t&f)return true;bool again=true;while(again){again=false;for(auto a:cs){if((a.p&t)||(a.n&f))continue;U p=a.p&~(t|f),n=a.n&~(t|f);U m=p|n;if(!m)return true;if(!(m&(m-1)) && !(p&n)){t|=p;f|=n;again=true;}}}return false;}
int main(int argc,char**argv){if(argc!=2)return 2;string file=argv[1],s;ifstream cn(file+".cnf"),pr(file+".cert");if(!cn||!pr)return 2;vector<C> cs;int nv=0,nc=0;while(getline(cn,s)){if(s.empty()||s[0]=='c')continue;if(s[0]=='p'){string a,b;istringstream st(s);st>>a>>b>>nv>>nc;continue;}cs.push_back(parse(s));}if(nv<1||nv>63||cs.size()!=size_t(nc))return 3;int count=0;bool empty=false;while(getline(pr,s)){if(s.empty()||s[0]=='c')continue;if(s[0]=='v'){auto a=parse(s.substr(1));if(a.p&a.n||__builtin_popcountll(a.p|a.n)!=nv||(a.p|a.n)!=(1ULL<<nv)-1)return 4;for(auto c:cs)if(!(c.p&a.p)&&!(c.n&a.n))return 5;cout<<file<<" SAT model valid\n";return 0;}if(s[0]=='d'){cerr<<"unexpected deletion\n";return 6;}auto a=parse(s);if(!rup(cs,a)){cerr<<"failed RUP "<<count<<' '<<s<<'\n';return 7;}cs.push_back(a);count++;if(!(a.p|a.n))empty=true;}if(!empty)return 8;cout<<file<<" UNSAT RUP valid, additions="<<count<<'\n';}
