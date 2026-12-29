// Spatial means in the translating coordinates of the two-mode shear.
// u=(d+V,c,h). The vertical component has streamwise frequencies 6 and 1.
// j runs over shear coordinates, i over streamwise coordinates.
#include <algorithm>
#include <cmath>
#include <complex>

using cd = std::complex<double>;
extern "C" void average(int n, double offset, double nu, double t, double c, double d,
                        double b, double F, double bar, double C, double barprime,
                        double cap, const cd *f, double *out) {
    constexpr double twopi = 6.2831853071795864769;
    const double diff=std::log((bar+b)/(F+b)), decay=std::exp(-nu*t);
    double total[16]={};
    for(int j=0;j<n;++j) {
        const double eta=twopi*(j+offset)/n, V=decay*std::sin(eta), Vy=decay*std::cos(eta);
        const double G1=c*Vy, G1y=-c*V;
        const cd I(0,1);
        // Vertical acceleration and its derivatives, before multiplying by exp(i k x).
        cd G3[2],G3y[2],hx[2],hxy[2];
        for(int p=0;p<2;++p) {
            int k=p?1:6;
            hx[p]=I*double(k)*f[p*n+j];
            hxy[p]=I*double(k)*f[(p+2)*n+j];
            G3[p]=(d+V)*hx[p]+c*f[(p+2)*n+j];
            G3y[p]=Vy*hx[p]+(d+V)*hxy[p]+c*f[(p+4)*n+j];
        }
        // The last two rows contain exp(i k x) at the shifted nodes.
        for(int i=0;i<n;++i) {
            const cd ex=f[6*n+i], ex1=f[7*n+i];
            const cd g6=G3[0]*ex, g1=G3[1]*ex1;
            const double Gz=(g6+g1).real(), g=std::sqrt(Gz*Gz+G1*G1);
            total[14]=std::max(total[14],g);
            if(g<=C) continue;
            const double Gzx=-(6.*g6+g1).imag(), Gzy=(G3y[0]*ex+G3y[1]*ex1).real();
            const double exx=G1/g, ez=Gz/g;
            // -e.AG and the mixed viscosity. The pressure is spatially constant.
            const double str=-ez*c*Vy*(hx[0]*ex+hx[1]*ex1).real();
            const double mix=-ez*2*nu*Vy*(hxy[0]*ex+hxy[1]*ex1).real();
            const double sig=str+mix;
            const double rx=ez*Gzx, ry=exx*G1y+ez*Gzy;
            const double ax=exx*Gzx, ay=exx*Gzy-ez*G1y;
            const double dr=nu*(rx*rx+ry*ry)/(g+b), N=nu*(ax*ax+ay*ay)/g;
            const double lc=std::log((g+b)/(C+b));
            const double lf=g>F?std::log((g+b)/(F+b)):0;
            const double L=g>bar?std::log((g+b)/(bar+b)):0;
            const double K=g>bar?L*sig-barprime*(g-bar)/(bar+b)+(diff-3*L)*N/4
                                  :(g>F?dr+lf*N/4:0.);
            total[0]+=lc*str;
            total[1]+=lc*mix;
            total[2]+=lc*N;
            total[3]+=(g>F?0:dr)+(lc-lf)*N/4;
            total[4]+=g-C;
            total[5]+=lf*sig;
            total[6]+=lf*N;
            total[7]+=std::max(0.,g-F);
            total[8]+=(g+b)*lf-std::max(0.,g-F);
            total[9]+=(g+b)*(lc-lf)-(g-C)+std::max(0.,g-F);
            total[10]+=K;
            total[11]+=std::min(std::max(0.,K),cap*g*std::sqrt(g));
            total[12]+=(g>F?dr:0)+lf*N/4;
            total[13]+=(g+b)*(lf-L)-std::max(0.,g-F)+std::max(0.,g-bar);
            total[15]+=std::max(0.,sig);
        }
    }
    for(int j=0;j<16;++j) out[j]=j==14?total[j]:total[j]/(double(n)*n);
}
