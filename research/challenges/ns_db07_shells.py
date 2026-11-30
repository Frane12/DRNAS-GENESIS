#!/usr/bin/env python3
"""NS-DB07: exact shell comparison with analytic infinite Fourier tail.
Candidate generator and full-space Bernstein residual from DB06.1.
"""
import argparse,json,math
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from gmpy2 import mpz
from ns_db06_restart import Bridge,D,P,up,root_up

def band(a,L):
    return min(L,math.isqrt(a-1)) if a>0 else -1

def eligible(i,j,k,L):
    # i,j,k are one-based radial upper bounds; L+1 denotes the tail.
    T=L+1
    if i<T and j<T:
        if k==T:return i+j>L
        if i+j<=k-1:return False
        if max(i-1-j,j-1-i)>=k:return False
        return True
    if k==T or (i==T and j==T):return True
    other=j if i==T else i
    return k>L-other

class Shells:
    def __init__(self,K,L):
        self.K=K;self.L=L;self.M=2*(K+L)+1;self.bytes=8*self.M**3
        self.ref_a=[i*i+j*j+k*k for i in range(-K,K+1) for j in range(-K,K+1) for k in range(-K,K+1)]
        self.src_a=np.array([i*i+j*j+k*k for i in range(-K-L,K+L+1) for j in range(-K-L,K+L+1) for k in range(-K-L,K+L+1)],dtype=np.int64)
        self.groups=[np.flatnonzero([band(int(a),L)==j for a in self.src_a]) for j in range(L+1)]
        self.masks=[]
        low_a=[i*i+j*j+k*k for i in range(-L,L+1) for j in range(-L,L+1) for k in range(-L,L+1)]
        for j in range(L):
            self.masks.append(self.pack([int(band(a,L)==j) for a in low_a],2*L+1))
        self.eligible=[[(i,j) for i in range(L+1) for j in range(L+1) if eligible(i+1,j+1,k+1,L)] for k in range(L)]
        self.tail_pairs=[(i,j) for i in range(L) for j in range(L) if i+j+2>L]
        self.lam=[i*i+1 for i in range(L)]
        self.rmin=[F(math.isqrt(a*P*P),P) for a in self.lam]+[F(L)]
    def pack(self,values,n):
        assert len(values)==n**3
        buf=bytearray(self.bytes);m=self.M
        for ix,w in enumerate(values):
            w=int(w)
            assert 0<=w<2**64
            if w:
                i,z=divmod(ix,n*n);j,k=divmod(z,n)
                off=8*((i*m+j)*m+k)
                buf[off:off+8]=w.to_bytes(8,'little')
        return mpz(int.from_bytes(buf,'little'))
    def weights(self,u,mid,end):
        b=(2*u,4*mid-u-end,2*end)
        out=[]
        for vecs in zip(*(zip(*(c.ravel() for c in v)) for v in b)):
            sq=max(sum(int(z)**2 for z in vec) for vec in vecs)
            out.append(root_up(sq,(2*D)**2))
        assert out==out[::-1] and out[len(out)//2]==0
        return out
    def coeff(self,weights):
        L=self.L;total=sum(weights);assert 0<=total<2**64
        p=self.pack(weights,2*self.K+1)
        C=[]
        for mask in self.masks:
            raw=int(p*mask).to_bytes(self.bytes,'little')
            v=np.frombuffer(raw,dtype='<u8')
            assert int(v.max())<=total
            C.append([F(int(v[g].max()),P) if len(g) else F(0) for g in self.groups])
        tail=[]
        for i in range(1,L+1):
            # For |q|<=i, |p+q|>L implies |p|>L-i.
            tail.append(F(sum((i+math.isqrt(a-1)+1)*w for a,w in zip(self.ref_a,weights) if a>(L-i)**2),P))
        return C,tail,F(total,P),F(sum(a*w for a,w in zip(self.ref_a,weights)),P)
    def direct_control(self,b):
        weights=self.weights(b,b,b);C,tail,V,W=self.coeff(weights)
        K,L=self.K,self.L
        pp=[(p,w) for p,w in zip(((i,j,k) for i in range(-K,K+1) for j in range(-K,K+1) for k in range(-K,K+1)),weights) if w]
        expected=[[0]*(L+1) for _ in range(L)]
        for x in range(-K-L,K+L+1):
            for y in range(-K-L,K+L+1):
                for z in range(-K-L,K+L+1):
                    q=(x,y,z);j=band(sum(i*i for i in q),L)
                    if j<0:continue
                    counts=[0]*L
                    for p,w in pp:
                        k=band(sum((a+b)**2 for a,b in zip(p,q)),L)
                        if 0<=k<L:counts[k]+=w
                    for k in range(L):expected[k][j]=max(expected[k][j],counts[k])
        assert C==[[F(w,P) for w in row] for row in expected]
        assert V==F(3,2) and W==F(3,2)
        print('NS_DB07_MATRIX_CONTROL exact packed shell matrix: PASS',flush=True)
    def comparison(self,U,C,tail,V,W,R):
        L=self.L
        rates=[-F(a) for a in self.lam];src=[]
        for k in range(L):
            linear=sum(c*y for c,y in zip(C[k],U))
            quad=sum(U[i]*U[j] for i,j in self.eligible[k])/2
            src.append((k+1)*(linear+quad)+R[k])
        A=V+sum(U)
        B=W+sum((i+1)**2*U[i] for i in range(L))
        q=F(L)*A-L*L if A<=2*L else A*A/4
        rates.append(q+B/(2*L))
        src.append(sum(tail[i]*U[i] for i in range(L))+sum((i+j+2)*U[i]*U[j] for i,j in self.tail_pairs)/2+R[-1])
        return rates,src
    def step(self,Y,C,tail,V,W,R,h):
        eps=F(1,10**9);U=[y+eps for y in Y]
        for it in range(40):
            q,f=self.comparison(U,C,tail,V,W,R)
            if any(h*a>=1 for a in q):return None
            end=[up(max((y+h*b)/(1-h*a),y+h*(a*y+b))) for y,a,b in zip(Y,q,f)]
            assert all(e>=0 and (e-y)/h>=max(a*y,a*e)+b for e,y,a,b in zip(end,Y,q,f))
            needs=[max(y,e) for y,e in zip(Y,end)]
            if all(n<c for n,c in zip(needs,U)):
                return end,U,q,f,it+1
            U=[c if n<c else up(n+max(eps,(n-y)/10)) for n,c,y in zip(needs,U,Y)]
            if sum(U)>100:return None
        return None
    def error_xminus(self,Y):
        return up(sum(y/r for y,r in zip(Y,self.rmin)))

def run(a):
    s=Bridge(a.K);s.control();sh=Shells(a.K,a.L)
    test=s.initial(F(1,2),'cyclic');sh.direct_control(test)
    _,_,_,R=s.residual(test,test,test,64,shell_cut=a.L)
    assert a.L>=2 and R[0]==F(3,2) and R[1]==F(3,4) and all(x==0 for x in R[2:])
    # All coefficients and square-root enclosures are exact rational bounds.
    # Check negative and positive growth supersolution branches on a synthetic slab.
    z=[F(0)]*(a.L+1);C=[[F(0)]*(a.L+1) for _ in range(a.L)];tail=[F(0)]*a.L
    assert sh.step(z,C,tail,F(0),F(0),z,F(1,64)) is not None
    r=F(a.ratio);b=s.initial(r,a.case);Y=z[:];t=F(0);T=F(a.T)
    best=s.norms(b,D,True);status='STRICT_ENTRY' if best<2 else 'BOUND_INCONCLUSIVE'
    rejected=0;trace=[];H=a.H
    while t<T and status!='STRICT_ENTRY' and len(trace)<a.maxsteps:
        while t+F(1,H)>T:H*=2
        accepted=False
        for _ in range(6):
            h=F(1,H)
            try:
                mid=s.advance(b,float(h)/2);end=s.advance(mid,float(h)/2)
                _,x,Rminus,R=s.residual(b,mid,end,H,shell_cut=a.L)
                C,tail,V,W=sh.coeff(sh.weights(b,mid,end))
            except ArithmeticError:
                H*=2;rejected+=1;continue
            val=sh.step(Y,C,tail,V,W,R,h)
            if val is None:
                H*=2;rejected+=1;continue
            E,U,q,f,it=val
            t+=h;err=sh.error_xminus(E);total=x+err
            row=dict(t=str(t),h=str(h),old=[str(y) for y in Y],end=[str(y) for y in E],caps=[str(y) for y in U],
              rates=[str(y) for y in q],forcing=[str(y) for y in f],R=[str(y) for y in R],Rminus=str(Rminus),
              reference_Xminus=str(x),error_Xminus=str(err),total_Xminus=str(total),reference_Xzero=str(V),reference_Xtwo=str(W),
              C=[[str(c) for c in row] for row in C],tail_linear=[str(c) for c in tail],iterations=it)
            trace.append(row);Y=E;b=end;best=min(best,total);accepted=True
            if len(trace)%8==0 or total<2:
                print('NS_DB07_STEP',json.dumps({k:row[k] for k in ('t','h','reference_Xminus','error_Xminus','total_Xminus','R','end')}),flush=True)
            if total<2:status='STRICT_ENTRY'
            # Allow the next slab to grow again, but avoid repeated rejection loops.
            if H>a.H and len(trace)%8==0:H//=2
            break
        if not accepted:break
    return dict(case=a.case,ratio=str(r),K=a.K,L=a.L,H=a.H,status=status,time=str(t),best_upper=str(best),best_decimal=float(best),
      error_Xminus=str(sh.error_xminus(Y)),rejected=rejected,accepted=len(trace),trace=trace,universal_regularity='UNKNOWN',registered_nhc_certificate=False)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--case',choices=('shear','cyclic'),default='cyclic')
    p.add_argument('--ratio',required=True);p.add_argument('--K',type=int,required=True);p.add_argument('--L',type=int,required=True)
    p.add_argument('--H',type=int,required=True);p.add_argument('--T',default='3');p.add_argument('--maxsteps',type=int,default=800)
    p.add_argument('--out',type=Path,default=Path('ns_db07.json'));a=p.parse_args()
    assert 2<=a.K<=8 and 2<=a.L<=12 and a.H>=32 and a.H&(a.H-1)==0 and F(a.T).denominator==1
    r=run(a);a.out.write_text(json.dumps(r,indent=2));print('NS_DB07_SUMMARY',json.dumps({k:v for k,v in r.items() if k!='trace'}),flush=True)
