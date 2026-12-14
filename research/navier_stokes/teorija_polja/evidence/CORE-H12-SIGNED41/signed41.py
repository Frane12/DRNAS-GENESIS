"""SIGNED41: signed strain and continuous spatial bounds on frozen H12.
Integer fixed-point Fourier grid + explicit root/rounding/interpolation error.
Floating eigvalsh only proposes an integer bound; exact Sylvester verifies it.
No point sampling alone is used as a supremum certificate. Research only.
"""
import json,sys,math
from pathlib import Path
from functools import lru_cache
from fractions import Fraction as F
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'CORE-H12-CLOSURE40'))
import closure40 as c
import phase40 as p
from gram import bern,sym,Q
from adapt import prev,q2,rt,up,make_row

def root(x):
    a=math.isqrt(int(x))
    return a+(a*a<x)

def atan_inv(k,n=32):
    return sum((F((-1)**j,(2*j+1)*k**(2*j+1)) for j in range(n)),F(0)), F(1,(2*n+1)*k**(2*n+1))
a,da=atan_inv(5);b,db=atan_inv(239)
PI=16*a-4*b; PIERR=16*da+4*db
assert 3<PI-PIERR<PI+PIERR<F(22,7)
R=2**22
DELTA=F(2,R)

@lru_cache(None)
def roots(n):
    assert n>=4 and n&(n-1)==0
    table=[]
    for j in range(n):
        x=2*PI*j/n
        re=im=F(0);term=F(1)
        for k in range(51):
            if k%4==0:re+=term
            elif k%4==1:im+=term
            elif k%4==2:re-=term
            else:im-=term
            term*=x/(k+1)
        rem=F(7**51,math.factorial(51))+2*PIERR
        u,w=round(R*re),round(R*im)
        assert abs(F(u,R)-re)+rem<=F(1,R)
        assert abs(F(w,R)-im)+rem<=F(1,R)
        table.append((u,w))
    return tuple(table)

def fft_integer(ar,ai,n):
    """Unnormalized positive-exponent radix-2 transform. All integer ops guarded."""
    bits=n.bit_length()-1
    rev=[int(format(i,'0%db'%bits)[::-1],2) for i in range(n)]
    tab=roots(n)
    for axis in range(3):
        ar=np.moveaxis(ar,axis,0)[rev].copy()
        ai=np.moveaxis(ai,axis,0)[rev].copy()
        for level in range(1,bits+1):
            m=2**level;h=m//2
            shape=(n//m,m)+ar.shape[1:]
            rr=ar.reshape(shape);ii=ai.reshape(shape)
            a=rr[:,:h].copy();b=ii[:,:h].copy()
            x=rr[:,h:].copy();y=ii[:,h:].copy()
            z=max(int(np.abs(ar).max()),int(np.abs(ai).max()))
            assert z*2*(R+1)<2**62 and 4*z<2**62
            tw=np.asarray([tab[j*n//m] for j in range(h)],dtype=np.int64)
            shp=(1,h)+(1,)*(ar.ndim-1)
            u=tw[:,0].reshape(shp);v=tw[:,1].reshape(shp)
            tr=(x*u-y*v)//R;ti=(x*v+y*u)//R
            rr[:,:h]=a+tr;rr[:,h:]=a-tr
            ii[:,:h]=b+ti;ii[:,h:]=b-ti
        ar=np.moveaxis(ar,0,axis);ai=np.moveaxis(ai,0,axis)
    return ar,ai

def integer_psd(m,q):
    """q I+m is positive definite at every grid point; exact int64 minors."""
    a=m[:,0,0]+q;d=m[:,1,1]+q;f=m[:,2,2]+q
    b=m[:,0,1];c=m[:,0,2];e=m[:,1,2]
    assert np.array_equal(m,m.transpose(0,2,1))
    assert max(int(np.abs(x).max()) for x in (a,b,c,d,e,f))<2**19
    return bool(np.all(a>0) and np.all(a*d-b*b>0) and
                np.all(a*d*f+2*b*c*e-a*e*e-d*c*c-f*b*b>0))

def sample_audit(coeff,den,ar,ai,B,n,err):
    for idx in ((0,0,0),(n//4,0,0),(n//2,n//4,3*n//4)):
        rr=[0]*ar.shape[-1];ii=[0]*ar.shape[-1]
        for k,(a,b) in coeff.items():
            phase=sum(k[j]*(idx[j]//(n//4)) for j in range(3))%4
            x,y=((a,b),(tuple(-v for v in b),a),
                 (tuple(-v for v in a),tuple(-v for v in b)),(b,tuple(-v for v in a)))[phase]
            rr=[u+v for u,v in zip(rr,x)];ii=[u+v for u,v in zip(ii,y)]
        for j in range(len(rr)):
            assert abs(F(int(ar[idx][j]),B)-F(rr[j],den))<=err
            assert abs(F(int(ai[idx][j]),B)-F(ii[j],den))<=err
            assert ii[j]==0

def grid_bound(coeff,den,n,mat):
    dim=9 if mat else 3
    if not coeff:return F(0),F(0),F(0)
    # Exact L1 coefficient envelope for each component, before quantization.
    L=max(F(sum(abs(a[j])+abs(b[j]) for a,b in coeff.values()),den) for j in range(dim))
    B=2**31
    while 16*B*R*(L+1)>2**62:B//=2
    assert B>=2**12
    ar=np.zeros((n,n,n,dim),dtype=np.int64);ai=np.zeros_like(ar)
    for k,(a,b) in coeff.items():
        assert coeff[prev.neg(k)]==(a,tuple(-v for v in b))
        idx=tuple(x%n for x in k)
        ar[idx]+=np.asarray([round(F(B*v,den)) for v in a],dtype=np.int64)
        ai[idx]+=np.asarray([round(F(B*v,den)) for v in b],dtype=np.int64)
    ar,ai=fft_integer(ar,ai,n)
    stages=3*(n.bit_length()-1);amp=(1+DELTA)**stages
    # Each input coefficient contributes once to each exact DFT output.
    # Root path error <= amp-1; per-butterfly floor error <=2/B.
    err=2*F(len(coeff),B)*amp+L*(amp-1)+F(2,B)*sum((2+DELTA)**j for j in range(stages))
    sample_audit(coeff,den,ar,ai,B,n,err)
    # Coarsen integers before cubic PSD products, and account for floor error.
    div=1
    largest=int(np.abs(ar).max())
    while largest//div+1>=2**16:div*=2
    coarse=ar//div
    err+=F(div,B)
    fac=3 if mat else 2
    gridnorm=F(root(int(np.sum(coarse*coarse,axis=-1).max()))*div,B)+fac*err
    # Trilinear interpolation error, sum of pure second derivatives.
    deriv=F(sum(q2(k)*root(sum(x*x+y*y for x,y in zip(a,b))) for k,(a,b) in coeff.items()),den)
    space=(PI+PIERR)**2*deriv/(2*n*n)
    norm=up(gridnorm+space)
    signed=F(0)
    if mat:
        M=coarse.reshape(-1,3,3)
        q=max(0,math.ceil(float(-np.linalg.eigvalsh(M.astype(np.float64))[:,0].min()))+1)
        if not integer_psd(M,q):
            q=int(np.sum(np.abs(M),axis=2).max())+1
        assert integer_psd(M,q)
        signed=up(F(q*div,B)+3*err+space)
    return norm,signed,up(fac*err+space)

STATS=[]
GRID=32
OLD_A=c.a_step

def coefficients(pol,j):
    S={};V={};M={}
    for k in set().union(*pol):
        z=bern(pol,k)[j];a,b=z[:3],z[3:];kk=q2(k)
        if not any(z):continue
        sr=tuple(-v for v in sym(k,b));si=sym(k,a)
        S[k]=(sr,si)
        V[k]=(tuple(2*kk*v for v in a),tuple(2*kk*v for v in b))
        M[k]=(tuple(kk*v for v in sr),tuple(kk*v for v in si))
    return S,V,M

def cell_rows(case,field,support,n):
    nu=F(case['nu']);h=1/(n*nu*case['K']**2)
    start=field
    for j in range(n):
        pol,raw,end=prev.polynomial(start,support,h,nu)
        assert pol[0]==start
        fa=prev.resbox(pol,raw,h,nu)
        z,_=make_row(pol,fa,support,case)
        _,(g,H),m=p.directional(pol,z['g'],z['H'])
        gminus=gnorm=Hnew=mminus=err=F(0)
        for k in range(4):
            S,V,M=coefficients(pol,k)
            sf,sg,se=grid_bound(S,6*Q,GRID,True)
            vf,_,ve=grid_bound(V,6*Q,GRID,False)
            mf,mg,me=grid_bound(M,6*Q,GRID,True)
            gnorm=max(gnorm,sf);gminus=max(gminus,sg)
            Hnew=max(Hnew,vf);mminus=max(mminus,mg)
            err=max(err,se,ve,me)
        # Existing H1 comparison uses CG*g, CG>=2/sqrt(3).
        # Here g=||S||F/sqrt(2) is only an H1 proxy, not an operator bound.
        G=min(g,up(rt(F(1,2))*gnorm));L=min(g,gminus)
        J=min(H,Hnew);M=min(m,mminus);K=case['K']
        z.update(g=G,gminus=L,H=J,m=M,dt=h,rm1sq=sum(x*x/q2(q) for q,x in fa.items()),
                 splits=[(k,rt(sum(q2(q)*x*x for q,x in fa.items() if q2(q)<=k*k)),
                          sum(x*x for q,x in fa.items() if q2(q)>k*k)) for k in (0,K,2*K)])
        stat=dict(cell=j+1,grid=GRID,old_g=g,old_H=H,old_m=m,g_H1_proxy=G,g_minus=L,H=J,m_minus=M,max_grid_allowance=err)
        STATS.append(stat)
        print('SIGNED41_RATIO',j+1,float(L/g) if g else 1,float(G/g) if g else 1,
              float(J/H) if H else 1,float(M/m) if m else 1,flush=True)
        actions=[up(prev.signed_action(pol,K,nu,h,s)) for s in (False,True)]
        yield z,actions
        start=end

def a_step(a,g,z,h,nu,split):
    return OLD_A(a,z['gminus'],z,h,nu,split)

def controls():
    k=(1,0,0);d=(1,0,0,0,-1,0,0,0,0);zero=(0,)*9
    coeff={k:(d,zero),prev.neg(k):(d,zero)}
    for n in (16,32):
        f,s,e=grid_bound(coeff,2,n,True)
        assert f*f>=2 and 1<=s<F(11,10)
        assert f<F(8,5)
    print('SIGNED41_INTEGER_GRID_CONTROLS_OK',flush=True)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions required')
    controls()
    if sys.argv[1]=='exact':raise SystemExit(0)
    GRID=int(sys.argv[5])
    assert GRID in (32,64)
    c.directional=p.directional # preserve the phase40 selection heuristic
    c.cell_rows=cell_rows
    c.a_step=a_step
    c.run(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3],bool(int(sys.argv[4])))
    (HERE/'signed41-stats.json').write_text(json.dumps(STATS,default=str,indent=2)+'\n')
