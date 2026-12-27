#!/usr/bin/env python3
"""Frozen Euler FAIL representative, direct separable non-FFT exact polynomial and shifted quadrature."""
import sys,json,hashlib,math
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from core512_exact_moment_degree_gate_tight_density import P,add,mul,dotmean,sqsum,parse,moments,gates,sqrtb
LD=np.longdouble
assert np.finfo(LD).nmant>=63
root=Path(__file__).parent
rows=json.loads((root/'core512_f4.json').read_text())['fields']
row=next(r for r in rows if r['id']=='near_laplacian_gram_21')
assert row['field_sha']=='ddd3abef26baeabc43d1a7c0a457172e376c2c50cfbd092528d6cdb32ecf2c9a'
u,K=parse(row);G=[[u[i].der(j) for j in range(3)] for i in range(3)]
w=[add([G[(i+2)%3][(i+1)%3],G[(i+1)%3][(i+2)%3].scale(-1)]) for i in range(3)]
Z=sqsum(w)
q=[add(mul(G[i][j],w[j]) for j in range(3)) for i in range(3)]
rho=add(mul(x,x) for x in w).scale(1/Z)
j=add(mul(w[i],q[i]) for i in range(3)).scale(1/Z);p=j.mean()
v=[add([q[i],w[i].scale(-p)]) for i in range(3)]
a=add(mul(x,x) for x in v).scale(1/Z)
h=add([j,rho.scale(-p)]);h2=mul(h,h)
V=a.mean();H=h2.mean();assert rho.mean()==1
_,M=moments(row);g=gates(K,M)
assert V==M['V'] and H==M['H0'] and g['N_Euler_Qsp']==197 and g['N_Euler_QKsp']==197
eps=F(1,16);R=F(g['rho_upper']);Q=F(g['q_upper']);S=F(g['S_lower'])
def ld(f):f=F(f);return LD(str(f.numerator))/LD(str(f.denominator))
pi=LD("3.141592653589793238462643383279502884")
def trig(fr):
    # reduced exact rational full-turn phase in [-1/2,1/2].
    fr=fr-F(math.floor(fr+F(1,2)));x=2*pi*ld(fr);x2=x*x
    v=LD(1);c=v;w=x;s=w
    for n in range(1,31):
        v=-v*x2/LD((2*n-1)*(2*n));c+=v
        w=-w*x2/LD((2*n)*(2*n+1));s+=w
    return c,s
def table(N,K,sh):
    return np.array([[trig(F(k,N)*(j+sh)) for k in range(-K,K+1)] for j in range(N)],dtype=LD)
class Direct:
    def __init__(self,poly,N,shift):
        K=max(abs(x) for k in poly.d for x in k) if poly.d else 0
        self.K=K;D=2*K+1
        self.Re=np.zeros((D,D,D),dtype=LD);self.Im=self.Re.copy()
        for k,(a,b) in poly.d.items():
            idx=tuple(x+K for x in k);self.Re[idx]=ld(F(a,poly.den));self.Im[idx]=ld(F(b,poly.den))
        self.tx,self.ty,self.tz=[table(N,K,s) for s in shift]
    def slab(self,i):
        c,s=self.tx[i,:,0],self.tx[i,:,1]
        cr=np.einsum('i,ijk->jk',c,self.Re)-np.einsum('i,ijk->jk',s,self.Im)
        ci=np.einsum('i,ijk->jk',s,self.Re)+np.einsum('i,ijk->jk',c,self.Im)
        dc=self.ty[:,:,0]@cr-self.ty[:,:,1]@ci
        ds=self.ty[:,:,1]@cr+self.ty[:,:,0]@ci
        return dc@self.tz[:,:,0].T-ds@self.tz[:,:,1].T
def pairwise(x):
    x=np.ravel(x).copy()
    while len(x)>1:
        n=len(x);k=n//2
        y=x[:2*k:2]+x[1:2*k:2]
        x=np.concatenate((y,x[-1:])) if n%2 else y
    return x[0]
def log_series(z):
    z2=z*z;term=z.copy() if hasattr(z,'copy') else z
    out=term.copy() if hasattr(term,'copy') else term
    for n in range(1,26):
        term=term*z2;out=out+term/LD(2*n+1)
    return 2*out
ln2=log_series(LD(1)/3)
def log1p16(rho):
    x=1+16*rho;m,e=np.frexp(x);y=2*m;z=(y-1)/(y+1)
    return log_series(z)+ln2*(e-1).astype(LD)
# Actual signed grid-to-continuum analytic error upper.
def analytic(N):
    m=(N-1-6*K)//(2*K);assert m>=0
    z=Q**(m+1);dl=2*z/((m+1)*(1-Q));d1=2*z/(S*(1-Q))
    return m,[2*(1+eps)*V*dl,4*V*dl,4*H*d1]
# Rounding bound from exact polynomial l1 and explicit pairwise reduction.
tau=F(1,10**15);roundtiny=F(1,10**17)
lr,la,lh=[x.l1() for x in (rho,a,h2)]
dr,da,dh=[tau*x for x in (lr,la,lh)]
bm=F(math.ceil(math.log2(float(1+16*R)))+1)
# Verify simple exact upper bound b<=bm using 2^bm>=1+16R and log2<1.
assert 2**int(bm)>=1+16*R
db=16*dr+tau
eb=db+roundtiny*(bm+db+1)
eB=dr*bm+(R+dr)*db+roundtiny*(R+dr)*(bm+db+1)
eab=da*bm+(la+da)*db+roundtiny*(la+da)*(bm+db+1)
eC0=eps*eb+roundtiny*(2+eps*(bm+db))
# V exact rational conversion + elementary final subtraction.
eq=eab+V*eC0+roundtiny*(1+la*(bm+db)+V*(2+eps*(bm+db)))
ek=eab+V*eB+roundtiny*(1+la*(bm+db)+V*(R+dr)*(bm+db))
ed=2*(dh/eps+(lh+dh)*dr/eps**2)+roundtiny*(1+2*(lh+dh)/eps)
ar=[eq,ek,ed]
out=[]
shifts=[(F(0),F(0),F(0)),(F(1,3),F(1,5),F(1,7))]
for N in (24,40,56,72,197):
    m,aq=analytic(N)
    for sh in shifts:
        polys=[Direct(x,N,sh) for x in (rho,a,h2)]
        sums=np.zeros((4,N),dtype=LD)
        for i in range(N):
            ro,aa,hh=[np.maximum(0,d.slab(i)) for d in polys] # exact polynomials nonnegative; clip rounding only.
            bb=log1p16(ro)
            sums[:,i]=[pairwise(bb),pairwise(ro*bb),pairwise(aa*bb),pairwise(2*hh/(ro+ld(eps)))]
        mb,BB,ab,DD=[pairwise(sums[k])/LD(N**3) for k in range(4)]
        C0=1-ld(eps)*mb
        vals=[ab-C0*ld(V),ab-BB*ld(V),DD]
        errs=[x+y for x,y in zip(aq,ar)]
        one=dict(N=N,shift=[str(x) for x in sh],degree=m,values=[str(x) for x in vals],analytic_error=[str(x) for x in aq],analytic_preview=[float(x) for x in aq],arithmetic_error=[str(x) for x in ar],arithmetic_preview=[float(x) for x in ar],total_preview=[float(x) for x in errs],ABS_guard=all(x<F(1,2*10**10) for x in errs))
        out.append(one);print('CORE512_EULER_SHIFTED '+json.dumps(one),flush=True)
        Path('core512_Euler_shifted_representative.json').write_text(json.dumps(dict(id=row['id'],field_sha=row['field_sha'],V=str(V),H=str(H),L1=[str(x) for x in (lr,la,lh)],rows=out),indent=2))
# Strict final overlap plus two independent grids absolute width below original threshold.
a0,a1=out[-2:];assert a0['ABS_guard'] and a1['ABS_guard']
for i in range(3):
    ve=abs(F(a0['values'][i])-F(a1['values'][i]))
    e0=F(a0['analytic_error'][i])+F(a0['arithmetic_error'][i]);e1=F(a1['analytic_error'][i])+F(a1['arithmetic_error'][i])
    assert ve<=e0+e1 and ve+e0+e1<F(1,10**10)
print('CORE512_EULER_SHIFTED_FINAL_PASS',row['field_sha'],flush=True)
