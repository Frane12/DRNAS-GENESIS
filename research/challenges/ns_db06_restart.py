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
    assert num>=0 and den>0
    q=math.isqrt(num*P*P//den)
    return q+(q*q*den<num*P*P)

class Bridge:
    def __init__(self,K):
        self.K=K;self.n=2*K+1;self.M=4*K+1
        self.k=np.indices((self.n,)*3,dtype=np.int64)-K
        self.a=np.sum(self.k*self.k,axis=0)
        self.inv=np.divide(1.,self.a,out=np.zeros_like(self.a,dtype=float),where=self.a!=0)
        self.q=np.indices((self.M,)*3,dtype=np.int64)-2*K
        self.q2=np.sum(self.q*self.q,axis=0)
        self.active=self.q2>0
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
        if not np.isfinite(a).all() or np.max(abs(a))>=10**10:raise ArithmeticError('candidate out of range')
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
        out=words[:,0].astype(object)+(words[:,1].astype(object)-(1<<63))*(1<<64)
        assert max(map(abs,out),default=0)<=bound
        return out.reshape((self.M,)*3)
    def control(self):
        # Exact signed convolution and pressure-projection smoke test.
        b=self.initial(F(1,2),'cyclic')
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
    def norms(self,b,scale,weighted):
        # b is a small or full box, all entries exact integers.
        k2=self.a if b.shape[1]==self.n else self.q2
        squares=np.sum(b.astype(object)**2,axis=0)
        total=0
        for q,a in zip(squares.ravel(),k2.ravel()):
            if q:
                assert a>0
                total+=root_up(int(q),scale*scale*(int(a) if weighted else 1))
        return F(total,P)
    def residual(self,u,mid,end,H):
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
        full=[np.pad(c.astype(object),self.pad) for c in b]
        a=self.q2.astype(object);k=self.q.astype(object)
        residuals=[]
        for l in range(5):
            n=np.zeros((3,self.M,self.M,self.M),dtype=object)
            for i in range(3):
                for j in range(i,3):
                    conv=mpz(0);bound=0
                    for p in range(3):
                        q=l-p
                        if not 0<=q<3:continue
                        c,m=product(p,i,q,j);w=C2[p]*C2[q]
                        conv+=w*c;bound+=w*m
                    z=self.unpack(conv,bound)
                    n[i]+=k[j]*z
                    if i!=j:n[j]+=k[i]*z
            bsum=np.zeros_like(full[0])
            for p in range(3):
                q=l-p
                if 0<=q<3:bsum+=C2[p]*C2[q]*full[p]
            deriv=2*H*S*C4[l]*((4-l)*(full[1]-full[0])+l*(full[2]-full[1]))
            visc=4*S*a*bsum
            proj=a*n-k*np.sum(k*n,axis=0)
            numerator=a*(deriv+visc)-4*proj
            # R_l numerator/(4*C4[l]*S^2*|k|^2); then weight by 1/|k|.
            sq=np.sum(numerator**2,axis=0)
            total=0
            for q,ak in zip(sq.ravel(),self.q2.ravel()):
                if q:
                    assert ak>0
                    den=4*C4[l]*S*S*int(ak)
                    total+=root_up(int(q),den*den*int(ak))
            residuals.append(F(total,P))
        return V,self.norms(end,D,True),max(residuals)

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
