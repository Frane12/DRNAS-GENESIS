#include "pcmax_capacity.hpp"
#include <fstream>
#include <iostream>
int main(int argc,char**argv){
 if(argc!=4)return 2;
 std::ifstream f(argv[1]);std::string prefix,fmt;int n,m;
 if(!(f>>prefix>>fmt>>n>>m)||prefix!="p"||fmt!="cnf"||n<1||m<1)return 2;
 std::vector<std::vector<int>> clauses(m);
 for(auto &c:clauses){int x;while(f>>x&&x)c.push_back(x);if(!f)return 2;}
 auto r=pcmax::analyze(clauses,n,argv[2],pcmax::Options{2.});
 std::cout<<r.reason<<"\n";
 if(!r.verified)return 0;
 std::ofstream out(argv[3]);out<<r.certificate_json<<"\n";return 20;
}

