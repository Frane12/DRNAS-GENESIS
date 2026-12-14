// Periodic, tensor-product Lagrange interpolation at arbitrary phase points.
#include <cmath>
#include <cstddef>
template <int K> void interpolate(const double* f, int n, const double* p, int N, double* out) {
    for(int u=0;u<N;++u) {
        double w[3][K]; int ix[3][K];
        for(int d=0;d<3;++d) {
            double x=p[3*u+d]*n/(2*std::acos(-1.0));
            int k=int(std::floor(x))-K/2+1;
            for(int i=0;i<K;++i) {
                double a=1.;
                for(int j=0;j<K;++j) if(i!=j) a*=(x-k-j)/(i-j);
                w[d][i]=a; ix[d][i]=((k+i)%n+n)%n;
            }
        }
        for(int c=0;c<3;++c) {
            double s=0.;
            for(int i=0;i<K;++i){
                double t=0.;
                for(int j=0;j<K;++j) {
                    const double *v=f+((c*n+ix[0][i])*n+ix[1][j])*n;
                    double a=0.;
                    for(int l=0;l<K;++l) a+=v[ix[2][l]]*w[2][l];
                    t+=a*w[1][j];
                }
                s+=t*w[0][i];
            }
            out[3*u+c]=s;
        }
    }
}
extern "C" void sample(const double* f,int n,const double* p,int N,double* out,int degree){
    if(degree==10) interpolate<10>(f,n,p,N,out);
    else interpolate<8>(f,n,p,N,out);
}
