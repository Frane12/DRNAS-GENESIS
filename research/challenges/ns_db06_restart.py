#!/usr/bin/env python3
"""NS-DB06: restarted quadratic reference, exact full-space Bernstein residual.
FFT is a candidate generator only; no FFT output is used as a certified residual.
"""
import argparse,json,math
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy.signal import fftconvolve
from gmpy2 import mpz

D=10**10
P=10**12
C2=(1,2,1); C4=(1,4,6,4,1)

def up(x):
    x=F(x)
    return F(-((-x.numerator*P)//x.denominator),P)

def root_up(num,den):
    assert type(num) is int and type(den) is int and num>=0 and den>0
    q=math.isqrt(num*P*P//den)
    q+=int(q*q*den<num*P*P)
    assert q*q*den>=num*P*P and (q==0 or (q-1)*(q-1)*den<num*P*P)
    return q

class Bridge:
    def __init__(self,K):
        self.K=K;self.n=2*K+1;self.M=4*K+1
        self.k=np.indices((self.n,)*3,dtype=np.int64)-K
        self.a=np.sum(self.k*self.k,axis=0)
        self.inv=np.divide(1.,self.a,out=np.zeros_like(self.a,dtype=float),where=self.a!=0)
        self.q=np.indices((self.M,)*3,dtype=np.int64)-2*K
        self.q2=np.sum(self.q*self.q,axis=0)
        self.active=self.q2>0
        self.coords=[tuple(map(int,v)) for v in self.q.reshape(3,-1).T]
        self.full_k2=[int(v) for v in self.q2.ravel()]
        self.crop=(slice(K,3*K+1),)*3
        self.pad=((0,0),)+((K,K),)*3
        self.width=16;self.half=1<<127
        self.bias=mpz(int.from_bytes(self.half.to_bytes(self.width,'little')*(self.M**3),'little'))
        self.indices=[((i*self.M+j)*self.M+k)*self.width for i in range(self.n) for j in range(self.n) for k in range(self.n)]
    def check(self,b):
        assert b.dtype==np.int64 and b.shape==(3,self.n,self.n,self.n)
        assert np.max(abs(b))<10**13
        assert np.array_equal(b,-b[:,::-1,::-1,::-1])
        assert np.all(np.sum(self.k*b,axis=0)==0)
    def initial(self,r,case):
        b=np.zeros((3,self.n,self.n,self.n),dtype=np.int64)
        a=r*D/2;assert a.denominator==1
        modes=[(0,(0,0,1)),(1,(1,0,0)),(2,(0,1,0))] if case=='cyclic' else [(0,(0,1,0))]
        for j,k in modes:
            for s in (-1,1):b[(j,)+tuple(self.K+s*x for x in k)]=-s*int(a)
        self.check(b);return b
    def rhs(self,b):
        # Candidate only. In imaginary sine Fourier coordinates:
        # B_k=P_k sum_j k_j (b_j*b_i)_k.
        n=np.zeros_like(b)
        for i in range(3):
            for j in range(i,3):
                c=fftconvolve(b[i],b[j],mode='full')[self.crop]
                n[i]+=self.k[j]*c
                if i!=j:n[j]+=self.k[i]*c
        n-=self.k*(np.sum(self.k*n,axis=0)*self.inv)
        return n-self.a*b
    def quantize(self,b):
        b=(b-b[:,::-1,::-1,::-1])/2
        a=np.rint(D*b*self.inv)
        if not np.isfinite(a).all() or np.max(abs(a))>=10**12:raise ArithmeticError('candidate out of range')
        a=a.astype(np.int64)
        out=self.a*a-self.k*np.sum(self.k*a,axis=0)
        self.check(out);return out
    def advance(self,b,h):
        u=b.astype(float)/D
        a=self.rhs(u);c=self.rhs(u+h*a/2);d=self.rhs(u+h*c/2);e=self.rhs(u+h*d)
        return self.quantize(u+h*(a+2*c+2*d+e)/6)
    def pack(self,b):
        pos=bytearray(self.M**3*self.width);neg=bytearray(len(pos))
        norm=0
        for offset,x in zip(self.indices,b.ravel()):
            x=int(x)
            if x:
                buf=pos if x>0 else neg
                buf[offset:offset+self.width]=abs(x).to_bytes(self.width,'little')
                norm+=abs(x)
        return mpz(int.from_bytes(pos,'little'))-mpz(int.from_bytes(neg,'little')),norm
    def unpack(self,value,bound):
        assert 0<=bound<self.half
        shifted=int(value+self.bias)
        assert 0<=shifted<1<<(self.width*8*self.M**3)
        raw=shifted.to_bytes(self.width*self.M**3,'little')
        words=np.frombuffer(raw,dtype='<u8').reshape(-1,2)
        # Force builtin arbitrary-precision integers BEFORE any arithmetic.
        out=[int(lo)+((int(hi)-(1<<63))<<64) for lo,hi in words]
        assert max(map(abs,out),default=0)<=bound
        return np.array(out,dtype=object).reshape((self.M,)*3)
    def control(self):
        # Exact signed convolution and pressure-projection smoke test.
        b=self.initial(F(3),'cyclic')
        p,n=self.pack(b[0]);q,m=self.pack(b[1])
        x=self.unpack(p*q,n*m)
        expected=np.zeros((self.M,)*3,dtype=object)
        for i in np.argwhere(b[0]):
            for j in np.argwhere(b[1]):
                expected[tuple(i+j)]+=int(b[0][tuple(i)])*int(b[1][tuple(j)])
        assert np.array_equal(x,expected)
        u=self.initial(F(1,10),'shear')
        _,_,R=self.residual(u,u,u,64)
        # Constant shear reference has residual A*u; nonlinearity vanishes.
        assert R==F(1,10)
        # Nonzero projected cyclic nonlinearity: 6 unit modes and 12 sqrt(2) modes.
        u=self.initial(F(1,2),'cyclic')
        _,_,R=self.residual(u,u,u,64)
        expected=F(3,2)+F(12*root_up(1,512),P)
        assert R==expected, (R,expected)
        # Nonconstant Bernstein reference: linear shear, known exact maximum residual.
        u0=self.initial(F(1,10),'shear');um=self.initial(F(1,5),'shear');u1=self.initial(F(3,10),'shear')
        V,X,R=self.residual(u0,um,u1,64)
        assert (V,X,R)==(F(3,10),F(3,10),F(131,10)), (V,X,R)
        assert root_up(2**200,1)==2**100*P
        print('NS_DB06_CONTROL exact packed convolution, nonlinear cyclic, time-dependent shear, large square: PASS',flush=True)
    def norms(self,b,scale,weighted):
        # b is a small or full box, all entries exact integers.
        k2=self.a if b.shape[1]==self.n else self.q2
        # No NumPy scalar products or squares in the verifier.
        total=0
        for vec,a in zip(zip(*(c.ravel() for c in b)),k2.ravel()):
            q=sum(int(z)**2 for z in vec);a=int(a)
            if q:
                assert a>0
                total+=root_up(q,scale*scale*(a if weighted else 1))
        return F(total,P)
    def residual(self,u,mid,end,H,shell_cut=None):
        # Quadratic Bernstein controls, all over S=2D.
        S=2*D
        b=np.stack((2*u,4*mid-u-end,2*end))
        for c in b:self.check(c)
        V=max(self.norms(c,S,False) for c in b)
        packed=[[self.pack(b[p,i]) for i in range(3)] for p in range(3)]
        # Cache the full convolution of each unordered pair of packed fields.
        products={}
        def product(p,i,q,j):
            key=tuple(sorted(((p,i),(q,j))))
            if key not in products:
                a,n=packed[p][i];c,m=packed[q][j]
                products[key]=(a*c,n*m)
            return products[key]
        # The certificate path is deliberately independent of NumPy object
        # arithmetic: projection, derivative, products and squares below are
        # performed solely with built-in Python arbitrary-precision integers.
        full=[[[int(x) for x in c.ravel()] for c in np.pad(v,self.pad)] for v in b]
        residuals=[];band_controls=[]
        for l in range(5):
            tensors={}
            for i in range(3):
                for j in range(i,3):
                    conv=mpz(0);bound=0
                    for p in range(3):
                        q=l-p
                        if not 0<=q<3:continue
                        c,m=product(p,i,q,j);w=C2[p]*C2[q]
                        conv+=w*c;bound+=w*m
                    tensors[i,j]=[int(x) for x in self.unpack(conv,bound).ravel()]
            pairs=[(p,l-p,C2[p]*C2[l-p]) for p in range(3) if 0<=l-p<3]
            total=0;bands=[0]*(shell_cut+1) if shell_cut is not None else None
            for ix,(k,a) in enumerate(zip(self.coords,self.full_k2)):
                if not a:
                    assert all(full[p][i][ix]==0 for p in range(3) for i in range(3))
                    continue
                n=[sum(k[j]*tensors[min(i,j),max(i,j)][ix] for j in range(3)) for i in range(3)]
                dp=sum(k[i]*n[i] for i in range(3))
                sq=0
                for i in range(3):
                    deriv=2*H*S*C4[l]*((4-l)*(full[1][i][ix]-full[0][i][ix])+l*(full[2][i][ix]-full[1][i][ix]))
                    visc=4*S*a*sum(w*full[p][i][ix] for p,q,w in pairs)
                    proj=a*n[i]-k[i]*dp
                    numerator=a*(deriv+visc)-4*proj
                    assert type(numerator) is int
                    sq+=numerator*numerator
                if sq:
                    den=4*C4[l]*S*S*a
                    total+=root_up(sq,den*den*a)
                    if bands is not None:
                        j=min(shell_cut,math.isqrt(a-1))
                        bands[j]+=root_up(sq,den*den)
            residuals.append(F(total,P))
            if bands is not None:band_controls.append(bands)
        result=(V,self.norms(end,D,True),max(residuals))
        if shell_cut is not None:
            return (*result,tuple(F(max(b[j] for b in band_controls),P) for j in range(shell_cut+1)))
        return result

def step_bound(y,V,R,h):
    cap=y+F(1,100);d=1-cap/2
    if d<=0:return None
    # z=X_1(error) >= y=X_-1(error), since the minimum |k| is one.
    # Max_{w>=1}(V*w-d*w*w) equals V-d when V<=2d, V²/(4d) otherwise.
    q=V-d if V<=2*d else V*V/(4*d)
    if 1-h*q<=0:return None
    Y=up((y+h*R)/(1-h*q))
    if q<0:Y=max(Y,up(y+h*(q*y+R)))
    if max(y,Y)>=cap:return None
    assert min(y,Y)>=0 and (Y-y)/h>=max(q*y,q*Y)+R and cap<2
    return Y,cap,q

def run(a):
    s=Bridge(a.K);s.control()
    r=F(a.ratio);b=s.initial(r,a.case)
    y=F(0);t=F(0);T=F(a.T);best=s.norms(b,D,True);trace=[];reject=0
    status='STRICT_ENTRY' if best<2 else 'BOUND_INCONCLUSIVE'
    # Always carry the error and exactly the same endpoint to the next slab.
    while t<T and status!='STRICT_ENTRY' and len(trace)<a.maxsteps:
        H=a.H
        while t+F(1,H)>T:H*=2
        accepted=False
        for _ in range(4):
            h=F(1,H)
            try:
                mid=s.advance(b,float(h)/2);end=s.advance(mid,float(h)/2)
                V,x,R=s.residual(b,mid,end,H)
            except ArithmeticError:
                H*=2;reject+=1;continue
            val=step_bound(y,V,R,h)
            if val is None:
                H*=2;reject+=1;continue
            Y,cap,q=val;t+=h
            row=dict(t=str(t),h=str(h),old_error=str(y),error=str(Y),V=str(V),R=str(R),q=str(q),cap=str(cap),reference_Xminus=str(x),total_Xminus=str(x+Y))
            trace.append(row)
            y=Y;b=end;best=min(best,x+y);accepted=True
            if len(trace)%8==0 or x+y<2:print('NS_DB06_STEP',json.dumps(row),flush=True)
            if x+y<2:status='STRICT_ENTRY'
            break
        if not accepted:break
    return dict(case=a.case,ratio=str(r),K=a.K,H=a.H,status=status,time=str(t),best_upper=str(best),best_decimal=float(best),error=str(y),rejected=reject,accepted=len(trace),trace=trace,universal_regularity='UNKNOWN',registered_nhc_certificate=False)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--case',choices=('cyclic','shear'),default='cyclic');p.add_argument('--ratio',required=True);p.add_argument('--K',type=int,required=True);p.add_argument('--H',type=int,required=True);p.add_argument('--T',default='3');p.add_argument('--maxsteps',type=int,default=800);p.add_argument('--out',type=Path,default=Path('ns_db06.json'));a=p.parse_args()
    assert 1<=a.K<=8 and a.H>=32 and a.H&(a.H-1)==0 and F(a.T).denominator==1
    r=run(a);a.out.write_text(json.dumps(r,indent=2));print('NS_DB06_SUMMARY',json.dumps({k:v for k,v in r.items() if k!='trace'}),flush=True)
