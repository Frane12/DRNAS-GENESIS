// Shared storage convention xx,yy,zz,xy,xz,yz from CORE 0.45.
#include "../concentration/moments.cpp"
using D=double;
static M dev(M v) {
    D m=(v[0]+v[1]+v[2])/3;
    for(int j=0;j<3;j++)v[j]-=m;
    return v;
}
// For each material marker sample the same polynomial interpolant and
// its exact directional derivative, including derivatives of stencil weights.
template<int L> void sample(int n,int m,const D*x,const D*u,const D*a,D*y) {
    for(int p=0;p<m;p++) {
        int ix[3][L]; D w[3][L],dw[3][L];
        for(int j=0;j<3;j++){
            D t=x[3*p+j]*n/(2*M_PI);
            t-=n*std::floor(t/n);
            int b=std::floor(t)-L/2+1;
            for(int i=0;i<L;i++){
                ix[j][i]=(b+i+n)%n;
                D v=1,d=0;
                for(int l=0;l<L;l++)if(i!=l){
                    d=(d*(t-b-l)+v)/(i-l);
                    v*=(t-b-l)/(i-l);
                }
                w[j][i]=v;
                dw[j][i]=u?d*u[3*p+j]*n/(2*M_PI):0;
            }
        }
        D f=0,h=0;
        for(int i=0;i<L;i++)for(int j=0;j<L;j++){
            const D*s=a+((long(ix[0][i])*n+ix[1][j])*n);
            D z=0,dz=0;
            for(int k=0;k<L;k++){
                D b=s[ix[2][k]];
                z+=b*w[2][k];
                dz+=b*dw[2][k];
            }
            D v=w[0][i]*w[1][j];
            f+=z*v;
            h+=dz*v+z*(dw[0][i]*w[1][j]+w[0][i]*dw[1][j]);
        }
        y[p]=f; y[p+m]=h;
    }
}
extern "C" void pick(int L,int n,int m,const D*x,const D*u,const D*a,D*y){
    if(L==8)sample<8>(n,m,x,u,a,y);
    else sample<12>(n,m,x,u,a,y);
}
// Global contractions on the entire padded grid. Each source row gives
// Z', I', (-sqrt(6) tr S^3)', chi'. No clipping before summation.
extern "C" void contract(long n,const D*s,const D*v,const D*l,D*out){
    for(long p=0;p<n;p++){
        M a=get(s,p,n),aa=mul(a,a);
        D q=dot(a,a),h=std::sqrt(q),m=-std::sqrt(6.)*dot(aa,a);
        out[0]+=q;out[1]+=h*q;out[2]+=m;
        M g=get(l,p,n);
        for(int k=0;k<5;k++){
            M b=dev(get(v+6*n*k,p,n));
            D z=dot(a,b);
            D*o=out+4*(k+1);
            o[0]+=2*z;o[1]+=3*h*z;o[2]-=3*std::sqrt(6.)*dot(aa,b);
            o[3]+=dot(g,b);
        }
    }
}
