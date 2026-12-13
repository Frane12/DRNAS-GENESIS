"""EXIT67: rational continuum Gamma bound of a tent-in-frequency, linear-in-time reconstruction.
Input node errors relative to the exact Picard reference remain OPEN.
Run: python exit67_gamma.py /path/to/exit64_pilot.py [m] [dt]
"""
import sys,math,json
from pathlib import Path
from fractions import Fraction as F
import numpy as np
T=F(12,5);a=F(31729,400000);S=2**30;U=10**7

def root_lower(q):return math.isqrt(q*U*U)
def mass_bounds(p,dk):
    n=p.shape[0];m=n//2
    raw=np.rint(np.stack((p.real,p.imag),axis=-1)*S).astype(np.int64).reshape(-1,6)
    assert np.max(np.abs(raw))<2**29 # no int64 square overflow
    ss=np.sum(raw*raw,axis=1);norm=[math.isqrt(int(x))+3 for x in ss] # sqrt(6)/2 + 1 < 3
    q=np.sum(np.stack(np.meshgrid(*([np.arange(-m,m+1)]*3),indexing='ij'),axis=-1)**2,axis=-1).ravel()
    groups={}
    for qq,nn in zip(q,norm):groups[int(qq)]=groups.get(int(qq),0)+nn
    out=[];sqrt3=F(root_lower(3)+1,U)
    for qq,nn in groups.items():
        lo=dk*max(F(0),F(root_lower(qq),U)-sqrt3)
        hi=dk*(F(root_lower(qq)+1,U)+sqrt3)
        out.append((lo,hi,dk**3*F(nn,S)))
    return out

def g_upper(rho):
    n,d=rho.numerator,rho.denominator
    return F(math.isqrt(U*U*d*d//(d*d+n*n))+1,U)

def gamma_upper(p,dk,cells=128):
    groups=mass_bounds(p,dk);M=sum(x[2] for x in groups)
    R=M/a;best=F(0)
    for j in range(cells):
        l=R*j/cells;h=R*(j+1)/cells
        L=sum(w*g_upper(min(F(1),l/sh,sl/h)) for sl,sh,w in groups)
        r=min(h,max(l,L/(2*a)));best=max(best,r*L-a*r*r)
    return best,M

def main():
    path=Path(sys.argv[1]);m=int(sys.argv[2]) if len(sys.argv)>2 else 12;dt=float(sys.argv[3]) if len(sys.argv)>3 else .1
    code=path.read_text();needle='p1=h+d1; p2=p1+d2; F=diff(p1,d2); rows.append';assert code.count(needle)==1
    code=code.replace(needle,'p1=h+d1; p2=p1+d2; F=diff(p1,d2); checkpoint(t,p2); rows.append')
    rows=[];dk=F(6,m)
    def checkpoint(t,p2):
        G,M=gamma_upper(p2,dk);rows.append((G,M));print('t',t,'Gamma upper',float(G),'M upper',float(M),flush=True)
    ns={'__name__':'exit64_import','checkpoint':checkpoint};exec(compile(code,str(path),'exec'),ns);ns['run'](m,float(dk),dt)
    h=T/(len(rows)-1);I=h*(sum(x[0] for x in rows[1:-1])+(rows[0][0]+rows[-1][0])/2)
    out=dict(status='rational bound for continuous tent spatial and affine time reconstruction of binary64 nodes only',N=2*m+1,dk=str(dk),dt=str(h),Gamma_upper=str(I),Gamma_upper_decimal=float(I),passes_reconstruction_only=I<=F(4,5),rows=[dict(t=str(i*h),Gamma_upper=str(g),Gamma_decimal=float(g),M_upper=str(M)) for i,(g,M) in enumerate(rows)])
    Path(__file__).with_name(f'exit67_gamma_{m}.json').write_text(json.dumps(out,indent=2)+'\n');print('integral Gamma upper',float(I),flush=True)
if __name__=='__main__':main()
