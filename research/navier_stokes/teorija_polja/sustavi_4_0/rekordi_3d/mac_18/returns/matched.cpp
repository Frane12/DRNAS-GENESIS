// Read-only use of the verified upstream MAC implementation from ZA_CODEX.
#define main archived_main
#include "replay.cpp"
#undef main
#include <fstream>
int main(int argc,char **argv){
  if(argc!=4) return 1;
  int n=std::stoi(argv[1]);
  double dt=std::stod(argv[2]);
  MacSolver solver(n);
  auto u=solver.initial(), stage=solver.allocate(), f=solver.allocate();
  std::ofstream out(argv[3],std::ios::binary);
  out.exceptions(std::ios::badbit|std::ios::failbit);
  double t=0;
  std::cout<<"t,E,Z,Y,omega,D\n"<<std::setprecision(17);
  for(double target:{0.,2.08,3.765,3.9265,4.}){
    while(target-t>1.e-12) {
      double h=std::min(dt,target-t);
      solver.rhs(u,f,false);
      for(int c=0;c<3;c++)for(int i=0;i<solver.count();i++)
        stage[c][i]=u[c][i]+h*f[c][i];
      solver.rhs(stage,f,false);
      for(int c=0;c<3;c++)for(int i=0;i<solver.count();i++)
        stage[c][i]=0.75*u[c][i]+0.25*(stage[c][i]+h*f[c][i]);
      solver.rhs(stage,f,false);
      for(int c=0;c<3;c++)for(int i=0;i<solver.count();i++)
        u[c][i]+=(2.0/3.0)*(stage[c][i]+h*f[c][i]-u[c][i]);
      t+=h;
    }
    t=target;
    auto info=solver.rhs(u,f,true);
    for(auto &v:u) out.write((const char*)v.data(),v.size()*sizeof(double));
    out.flush();
    std::cout<<t;
    for(double value:info)std::cout<<","<<value;
    std::cout<<std::endl;
  }
}
