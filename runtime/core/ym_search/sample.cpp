#define YM38_LINK_LIBRARY
#include "base.cpp"

double plaquette_beta(int m, int n, double spatial, double temporal) {
    return m==3 || n==3 ? temporal : spatial;
}

Q weighted_staple(const Lattice& grid, int i, int m, double spatial, double temporal) {
    Q sum{0,0,0,0};
    const auto& u=grid.U;
    for (int n=0;n<4;++n) if (n!=m) {
        int j=grid.dn[i][n];
        Q backward=adj(u[j][n])*u[j][m]*u[grid.up[j][m]][n];
        Q forward=u[i][n]*u[grid.up[i][n]][m]*adj(u[grid.up[i][m]][n]);
        sum=sum+plaquette_beta(m,n,spatial,temporal)*(forward+backward);
    }
    return sum;
}

double action(const Lattice& grid, double spatial, double temporal) {
    double result=0;
    for(int i=0;i<grid.V;++i)for(int m=0;m<4;++m)for(int n=m+1;n<4;++n)
        result+=plaquette_beta(m,n,spatial,temporal)*grid.face(grid.U,i,m,n);
    return result;
}

void anisotropic_sweep(Lattice& grid, double spatial, double temporal) {
    for(int i=0;i<grid.V;++i)for(int m=0;m<4;++m) {
        auto staple=weighted_staple(grid,i,m,spatial,temporal);
        double len=length(staple);
        grid.U[i][m]=len>0 ? grid.draw(len)*((1/len)*staple) : grid.draw(0);
    }
}

#include "measure_basis.hpp"

int main(int argc,char** argv) {
    if(argc!=8) return 2;
    int l=stoi(argv[1]), t=stoi(argv[2]), seed=stoi(argv[3]);
    double delta=stod(argv[4]);
    int warm=stoi(argv[5]), samples=stoi(argv[6]);
    string start=argv[7];
    if(l<4||l%2||t<3||delta<=0||warm<0||samples<0||samples%16)return 2;
    Lattice grid(l,t,seed);
    double spatial=delta, temporal=2/delta;
    if(start=="hot"||start=="check") {
        for(auto& row:grid.U)for(auto& u:row)u=grid.draw(0);
    } else if(start!="cold") return 2;
    if(start=="check") {
        int i=grid.V/3, m=1;
        Q u=grid.U[i][m], v=grid.draw(0), s=weighted_staple(grid,i,m,spatial,temporal);
        double old=action(grid,spatial,temporal);
        grid.U[i][m]=v;
        if(abs(action(grid,spatial,temporal)-old-(v*adj(s)).a+(u*adj(s)).a)>1e-7)
            throw runtime_error("anisotropic staple action mismatch");
        auto before=measure(grid);
        vector<Q> rotation(grid.V);
        for(auto& q:rotation)q=grid.draw(0);
        for(int j=0;j<grid.V;++j)for(int k=0;k<4;++k)
            grid.U[j][k]=rotation[j]*grid.U[j][k]*adj(rotation[grid.up[j][k]]);
        auto after=measure(grid);
        for(size_t j=0;j<before.size();++j)
            if(abs(after[j]-before[j])>1e-10) throw runtime_error("observable gauge check");
        cout<<"Wilson action and observable checks passed\n";
        return 0;
    }
    cout<<setprecision(15);
    Obs sum{};
    for(int n=0;n<warm+samples;++n) {
        anisotropic_sweep(grid,spatial,temporal);
        if(n<warm)continue;
        auto vals=measure(grid);
        for(size_t j=0;j<vals.size();++j)sum[j]+=vals[j]/16;
        if((n-warm+1)%16==0) {
            for(size_t j=0;j<sum.size();++j)cout<<(j?",":"")<<sum[j];
            cout<<endl;
            sum={};
        }
    }
}
