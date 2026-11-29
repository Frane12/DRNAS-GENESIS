constexpr int basis_count=8;
using Amplitude=array<complex<double>,basis_count>;
using Obs=array<double,3*basis_count*basis_count>;

// Four single-loop SU(2) characters, three separated loop products,
// and one symmetric mixed cubic product.
Obs measure(const Lattice& grid) {
    const int L=grid.L, space=L*L*L;
    vector<complex<double>> phase(L);
    for(int z=0;z<L;++z)phase[z]=polar(1.,2*pi*z/L);
    Obs result{};
    for(int t=0;t<grid.T;++t)for(int normal=0;normal<3;++normal) {
        int a=(normal+1)%3,b=(normal+2)%3;
        array<Amplitude,4> packed{};
        for(int y=0;y<L;++y)for(int x=0;x<L;++x) {
            vector<double> w(L);
            for(int z=0;z<L;++z) {
                array<int,3> pos{};
                pos[a]=x;pos[b]=y;pos[normal]=z;
                int i=t*space+pos[0]+L*(pos[1]+L*pos[2]);
                w[z]=grid.face(grid.U,i,a,b);
            }
            Amplitude amplitude{};
            vector<Amplitude> derivative(L);
            for(int z=0;z<L;++z) {
                double p0=1,p1=2*w[z],d0=0,d1=2;
                for(int n=0;n<4;++n) {
                    amplitude[n]+=phase[z]*p1;
                    derivative[z][n]+=phase[z]*d1;
                    double p2=2*w[z]*p1-p0;
                    double d2=2*p1+2*w[z]*d1-d0;
                    p0=p1;p1=p2;d0=d1;d1=d2;
                }
                for(int r=1;r<=3;++r) {
                    int other=(z+r)%L,ch=3+r;
                    amplitude[ch]+=phase[z]*w[z]*w[other];
                    derivative[z][ch]+=phase[z]*w[other];
                    derivative[other][ch]+=phase[z]*w[z];
                }
                int q=(z+1)%L;
                amplitude[7]+=phase[z]*(w[z]*w[z]*w[q]+w[z]*w[q]*w[q])/2.;
                derivative[z][7]+=phase[z]*(2*w[z]*w[q]+w[q]*w[q])/2.;
                derivative[q][7]+=phase[z]*(w[z]*w[z]+2*w[z]*w[q])/2.;
            }
            auto& pack=packed[(x%2)+2*(y%2)];
            for(int i=0;i<basis_count;++i)pack[i]+=amplitude[i];
            for(int i=0;i<basis_count;++i)for(int j=0;j<basis_count;++j) {
                int ij=i*basis_count+j;
                result[ij]+=real(conj(amplitude[i])*amplitude[j]);
                for(int z=0;z<L;++z)
                    result[2*basis_count*basis_count+ij]+=(1-w[z]*w[z])*real(conj(derivative[z][i])*derivative[z][j]);
            }
        }
        for(auto& pack:packed)for(int i=0;i<basis_count;++i)for(int j=0;j<basis_count;++j)
            result[basis_count*basis_count+i*basis_count+j]+=real(conj(pack[i])*pack[j]);
    }
    for(auto& value:result)value/=3.*grid.T*space;
    return result;
}
