// Explicit small-radix DFT for the normwise rounding check.
// Positive sign, no normalization. Roots supplied by the rational check.
#include <cassert>
#include <initializer_list>
#include <limits>
#include <cfenv>
#include <cmath>

struct C { double x, y; };
inline C operator+(C a, C b) { return {a.x+b.x,a.y+b.y}; }
inline C operator*(C a, C b) { return {a.x*b.x-a.y*b.y, a.x*b.y+a.y*b.x}; }
static_assert(sizeof(C)==2*sizeof(double) && std::numeric_limits<double>::is_iec559);

template<int N, int M>
void line(C *dst, const C *src, const C *roots) {
    if constexpr (M==1) {
        *dst=*src;
    } else {
        constexpr int r=(M%3==0)?3:((M%2==0)?2:5), m=M/r;
        static_assert(M%r==0);
        for(int p=0;p<r;++p) line<N,m>(dst+m*p,src+(N/M)*p,roots);
        for(int j=0;j<m;++j) {
            C v[r];
            for(int p=0;p<r;++p) v[p]=dst[m*p+j];
            for(int t=0;t<r;++t) {
                C z=v[0];
                for(int p=1;p<r;++p)
                    z=z+v[p]*roots[(((j+t*m)*p)%M)*(N/M)];
                dst[t*m+j]=z;
            }
        }
    }
}

template<int N>
void cube(C *data,const C *roots) {
    for(int s:{1,N,N*N}){
        #pragma omp parallel for schedule(static) num_threads(4)
        for (int l=0;l<N*N;++l) {
            C a[N], b[N];
            const int start=(l/s)*(s*N)+(l%s);
            for(int i=0;i<N;++i) a[i]=data[start+i*s];
            line<N,N>(b,a,roots);
            for(int i=0;i<N;++i) data[start+i*s]=b[i];
        }
    }
}

extern "C" int transform(C *data, const C *roots, int n) {
    if(std::fegetround()!=FE_TONEAREST) return 1;
    if(n==324) cube<324>(data,roots);
    else if(n==160) cube<160>(data,roots);
    else return 2;
    return 0;
}
