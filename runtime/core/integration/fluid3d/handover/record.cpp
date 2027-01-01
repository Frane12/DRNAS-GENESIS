// Extra passive records, on exactly the four stage velocities returned by advance.cpp.
// No interpolation in time and no pressure or marker feedback into the velocity.
#include "advance.cpp"

static void memory_rhs(Box &g,const C *a,C *r,int count){
    int M=g.M;
    // The native velocity is recovered from this stage, independently of the dye.
    #pragma omp parallel for
    for(int d=0;d<3+count;d++){
        auto &f=g.freq[d];
        std::fill(f.begin(),f.end(),0.);
        for(int j=0;j<M;j++) f[g.modes[j].index]=a[(d<3?d:d+1)*M+j];
        fftw_execute_dft_c2r(g.backward,f.data(),g.p[d].data());
    }
    for(int m=0;m<count;m++){
        // p[3+m] is never overwritten. Use a private, aligned real scratch buffer.
        #pragma omp parallel for
        for(int d=0;d<3;d++){
            Vec temp(g.L);
            for(int j=0;j<g.L;j++) temp[j]=g.p[d][j]*g.p[3+m][j];
            fftw_execute_dft_r2c(g.forward,temp.data(),g.freq[d].data());
        }
        #pragma omp parallel for
        for(int j=0;j<M;j++){
            const Mode &k=g.modes[j];
            int i=k.index,l=(4+m)*M+j;
            r[l]=-I(k.a*g.freq[0][i]+k.b*g.freq[1][i]+k.c*g.freq[2][i])/double(g.L)
                 -g.nu*k.q*a[l];
        }
    }
}

extern "C" int remember(Box* grid,C *a,double *x,int count,double interval,double dt,double cfl,double *cost,int channels){
    if(channels<1 || channels>2) return -1;
    Box &g=*grid;
    int steps=0,M=g.M,size=M*(4+channels);
    double t=0,price[3],h=0;
    Field b(size),r(size),sum(size);
    Vec y(3*count),v(3*count),total(3*count);
    while(t<interval-1e-12){
        if(++steps>100000) return -1;
        for(int j=0;j<4;j++){
            C *state=j?b.data():a;
            double speed=g.rhs(state,r.data(),j?y.data():x,v.data(),count,price,j==0);
            memory_rhs(g,state,r.data(),channels);
            if(j==0) h=std::min({interval-t,dt,cfl/std::max(speed,1e-12),.2/(g.nu*g.K*g.K*g.lens*g.lens)});
            if(!(h>1.e-13 && std::isfinite(price[0]+price[1]+price[2]))) return -1;
            double m=(j==0||j==3)?1.:2.,delta=(j<2?h/2:h);
            for(int l=0;l<3;l++) cost[l]+=m*h*price[l]/6;
            #pragma omp parallel for
            for(int l=0;l<size;l++){
                sum[l]=j?sum[l]+m*r[l]:r[l];
                if(j==3) a[l]+=h/6*sum[l];
                else b[l]=a[l]+delta*r[l];
            }
            for(int l=0;l<3*count;l++){
                total[l]=j?total[l]+m*v[l]:v[l];
                if(j==3) x[l]+=h/6*total[l];
                else y[l]=x[l]+delta*v[l];
            }
        }
        #pragma omp parallel for
        for(int l=0;l<M;l++) project(a[l],a[l+M],a[2*M+l],g.modes[l]);
        t+=h;
    }
    return steps;
}
