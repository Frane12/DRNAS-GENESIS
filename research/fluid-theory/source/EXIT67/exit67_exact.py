"""EXIT67: exact NTT/CRT stress convolution of binary64 pilot nodes.
Not a continuum certificate. Requires numpy/scipy and EXIT64 pilot script.
Run: python exit67_exact.py /path/to/exit64_pilot.py [m] [dt]
"""
import sys,json,math
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from scipy.fft import fftn,ifftn,next_fast_len
P=(998244353,1004535809); ROOT=3

def ntt(x,p,axis,inv):
    n=x.shape[axis];bits=n.bit_length()-1
    assert n==1<<bits and (p-1)%n==0
    rev=[int(f'{i:0{bits}b}'[::-1],2) for i in range(n)]
    a=np.take(np.moveaxis(x,axis,-1),rev,axis=-1).copy()
    root=pow(ROOT,(p-1)//n,p);assert pow(root,n//2,p)==p-1
    if inv:root=pow(root,-1,p)
    for h in (1<<j for j in range(bits)):
        v=a.reshape(*a.shape[:-1],n//(2*h),2,h)
        u=v[...,0,:].copy();w=np.array([pow(root,j*n//(2*h),p) for j in range(h)],dtype=np.int64)
        b=v[...,1,:]*w%p;v[...,0,:]=(u+b)%p;v[...,1,:]=(u-b)%p
    if inv:a=a*pow(n,-1,p)%p
    return np.moveaxis(a,-1,axis)

def trans(a,p,inv=False):
    for axis in range(3):a=ntt(a,p,axis,inv)
    return a

def crt(a,b):
    p,q=P;z=a+p*((b-a)*pow(p,-1,q)%q);return np.where(z>p*q//2,z-p*q,z)

def stress(a,b):
    n=a.shape[0];N=1<<(2*n-2).bit_length();m=n//2;sl=(slice(m,m+n),)*3
    pairs=[(i,j) for i in range(3) for j in range(i,3)]
    for bits in range(36,15,-1):
        S=2**bits; ar,ai,br,bi=[np.rint(x*S).astype(np.int64) for x in (a.real,a.imag,b.real,b.imag)]
        aa=np.abs(ar)+np.abs(ai);bb=np.abs(br)+np.abs(bi)
        sa=[sum(map(int,aa[...,j].ravel())) for j in range(3)];sb=[sum(map(int,bb[...,j].ravel())) for j in range(3)]
        ma=[int(aa[...,j].max()) for j in range(3)];mb=[int(bb[...,j].max()) for j in range(3)]
        bound=max(min(sa[i]*mb[j],ma[i]*sb[j])+min(sb[i]*ma[j],mb[i]*sa[j])+min(sb[i]*mb[j],mb[i]*sb[j]) for i,j in pairs)
        if 2*bound<P[0]*P[1]:break
    else:raise ValueError('CRT range insufficient')
    out=[]
    for p in P:
        assert all(p%d for d in range(2,math.isqrt(p)+1))
        ii=pow(ROOT,(p-1)//4,p);assert ii*ii%p==p-1
        signs=[]
        for sign in [1,-1]:
            c=sign*ii%p
            def fft(r,i):
                v=np.zeros((N,)*3,dtype=np.int64);v[:n,:n,:n]=(r%p+(i%p)*c)%p;return trans(v,p)
            fa=[fft(ar[...,j],ai[...,j]) for j in range(3)];fb=[fft(br[...,j],bi[...,j]) for j in range(3)]
            vals=[]
            for i,j in pairs:
                ft=(fa[i]*fb[j]%p+fb[i]*fa[j]%p+fb[i]*fb[j]%p)%p
                vals.append(trans(ft,p,True)[:2*n-1,:2*n-1,:2*n-1].copy())
            signs.append(np.stack(vals,axis=-1))
        x,y=signs;out.append(((x+y)*pow(2,-1,p)%p,(x-y)%p*pow(2*ii,-1,p)%p))
    rr=crt(out[0][0],out[1][0]);ri=crt(out[0][1],out[1][1])
    assert int(np.max(np.abs(rr)))<=bound and int(np.max(np.abs(ri)))<=bound
    # direct convolution independent of NTT at fixed interior/output-boundary indices.
    for k in [(0,0,0),(n-1,n-1,n-1),(n,n-1,n-2),(2*n-2,2*n-2,2*n-2)]:
        lo=[max(0,z-n+1) for z in k];hi=[min(n-1,z) for z in k]
        l=tuple(slice(x,y+1) for x,y in zip(lo,hi));rev=tuple(slice(k[i]-hi[i],k[i]-lo[i]+1) for i in range(3))
        for q,(i,j) in enumerate(pairs):
            def prod(x,y,u,v):
                x=x[l+(i,)].astype(object);y=y[l+(i,)].astype(object)
                u=u[rev+(j,)][::-1,::-1,::-1].astype(object);v=v[rev+(j,)][::-1,::-1,::-1].astype(object)
                return (int(np.sum(x*u-y*v)),int(np.sum(x*v+y*u)))
            z=[prod(ar,ai,br,bi),prod(br,bi,ar,ai),prod(br,bi,br,bi)]
            assert sum(t[0] for t in z)==rr[k+(q,)] and sum(t[1] for t in z)==ri[k+(q,)]
    return rr,ri,bound,S,(ar,ai,br,bi)

def exact_norm(rr,ri,dk,S):
    n=rr.shape[0];m=n//2;D=10**12;lo=hi=0
    for idx in np.ndindex(n,n,n):
        k=[j-m for j in idx];r2=sum(j*j for j in k)
        if not r2:continue
        ss=0
        for z in (rr,ri):
            c=list(map(int,z[idx]));v=[c[0]*k[0]+c[1]*k[1]+c[2]*k[2],c[1]*k[0]+c[3]*k[1]+c[4]*k[2],c[2]*k[0]+c[4]*k[1]+c[5]*k[2]]
            q=sum(k[i]*v[i] for i in range(3));ss+=sum((r2*v[i]-k[i]*q)**2 for i in range(3))
        l=math.isqrt(ss*D*D//r2**3);lo+=l;hi+=l+1
    fac=dk**6/F(S*S*D);return lo*fac,hi*fac

def tent_bound(rr,ri,dk,S):
    # For trilinear input hats, the convolution has nonnegative tensor cubic B-spline weights.
    # Each weight integrates to dk^3. For complex symmetric T, |P_n T n| <= |dev T|_F/sqrt(2).
    # Integrate the positive majorant over ALL output modes (no finite output cut).
    D=10**8;total=0
    for a,b in zip(rr.reshape(-1,6),ri.reshape(-1,6)):
        q=0
        for row in (a,b):
            c=list(map(int,row));tr=c[0]+c[3]+c[5]
            q+=sum((3*c[i]-tr)**2 for i in (0,3,5))+18*sum(c[i]**2 for i in (1,2,4))
        total+=math.isqrt(q*D*D//18)+1
    return dk**6*F(total,S*S*D)

def audit(a,b,dk,label):
    rr,ri,bound,S,q=stress(a,b);ar,ai,br,bi=q;n=a.shape[0];m=n//2
    mass=lambda x,y:dk**3*F(sum(map(int,np.abs(x).ravel()))+sum(map(int,np.abs(y).ravel())),S)
    ma,mb=mass(ar,ai),mass(br,bi);e=F(5,4)*dk**3*n**3/S
    err=2*(ma*e+mb*e+e*e)+2*mb*e+e*e # safe symmetric unprojected factor 1
    full_rr,full_ri=rr,ri
    rr=rr[m:m+n,m:m+n,m:m+n];ri=ri[m:m+n,m:m+n,m:m+n]
    l,h=exact_norm(rr,ri,dk,S)
    tent=tent_bound(full_rr,full_ri,dk,S)
    pad=next_fast_len(2*n-1);sl=(slice(m,m+n),)*3
    aq=(ar+1j*ai)/S;bq=(br+1j*bi)/S
    fa=[fftn(aq[...,i],s=(pad,)*3) for i in range(3)];fb=[fftn(bq[...,i],s=(pad,)*3) for i in range(3)]
    fftdef=scale=0.
    for idx,(i,j) in enumerate((i,j) for i in range(3) for j in range(i,3)):
        vv=ifftn(fa[i]*fb[j]+fb[i]*fa[j]+fb[i]*fb[j])[sl];ex=(rr[...,idx]+1j*ri[...,idx])/S**2
        fftdef=max(fftdef,float(np.max(np.abs(vv-ex))));scale=max(scale,float(np.max(np.abs(ex))))
    return dict(label=label,N=n,dk=str(dk),S=S,crt_bound=bound,crt_modulus=P[0]*P[1],rounded_norm_lower=str(l),rounded_norm_upper=str(h),input_rounding_upper=str(err),binary64_node_norm_lower=float(max(0,l-err)),binary64_node_norm_upper=float(h+err),input_rounding_decimal=float(err),tent_continuous_norm_upper=str(tent),tent_continuous_upper_decimal=float(tent+err),fft_stress_max_absolute_defect=fftdef,fft_stress_relative_to_max=fftdef/max(scale,1e-300))

def main():
    path=Path(sys.argv[1]);m=int(sys.argv[2]) if len(sys.argv)>2 else 12;dt=float(sys.argv[3]) if len(sys.argv)>3 else .1
    code=path.read_text();needle='p1=h+d1; p2=p1+d2; F=diff(p1,d2); rows.append';assert code.count(needle)==1
    code=code.replace(needle,'p1=h+d1; p2=p1+d2; F=diff(p1,d2); checkpoint(t,h,d1,p1,d2); rows.append')
    rows=[];dk=F(6,m)
    def checkpoint(t,h,d1,p1,d2):
        if abs(t-1.2)<1e-9 or abs(t-2.4)<1e-9:
            for a,b,tag in [(h,d1,'second_source'),(p1,d2,'residual')]:
                r=audit(a,b,dk,f'{tag}@{t:g}');rows.append(r);print(json.dumps(r),flush=True)
    ns={'__name__':'exit64_import','checkpoint':checkpoint};exec(compile(code,str(path),'exec'),ns);ns['run'](m,float(dk),dt)
    out=dict(status='exact discrete convolution on rounded binary64 pilot nodes; continuum and node evolution not certified',rows=rows)
    Path(__file__).with_name(f'exit67_exact_{m}.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
