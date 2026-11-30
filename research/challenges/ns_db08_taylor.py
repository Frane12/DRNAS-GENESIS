#!/usr/bin/env python3
"""NS-DB08: restarted Taylor references and signed exact time-space residual.
Candidate coefficients may be approximate. Only exact polynomial residuals certify slabs.
"""
import argparse,json,math
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy.signal import fftconvolve
from gmpy2 import mpz
from ns_db06_restart import Bridge,D,P,up,root_up

class Taylor:
    def __init__(self,K,p):
        self.s=Bridge(K);self.p=p;self.block=self.s.M**3;self.width=16
        self.n=(2*p+1)*self.block;self.half=1<<127
        self.bias=mpz(int.from_bytes(self.half.to_bytes(16,'little')*self.n,'little'))
    def nonlinear(self,a,b):
        s=self.s;n=np.zeros_like(a)
        for i in range(3):
            for j in range(3):
                n[i]+=s.k[j]*fftconvolve(a[j],b[i],mode='full')[s.crop]
        return n-s.k*(np.sum(s.k*n,axis=0)*s.inv)
    def candidate(self,b,H):
        s=self.s;cs=[b]
        for n in range(self.p):
            fields=[x.astype(float)/D for x in cs]
            v=-s.a*fields[n]
            for j in range(n+1):v+=self.nonlinear(fields[j],fields[n-j])
            cs.append(s.quantize(v/(H*(n+1))))
        end=np.sum(np.stack(cs),axis=0,dtype=np.int64);s.check(end)
        return cs,end
    def pack(self,cs,i):
        pos=bytearray((self.p+1)*self.block*self.width);neg=bytearray(len(pos))
        norm=0
        for d,c in enumerate(cs):
            for offset,x in zip(self.s.indices,c[i].ravel()):
                x=int(x)
                if x:
                    off=d*self.block*self.width+offset
                    buf=pos if x>0 else neg
                    buf[off:off+16]=abs(x).to_bytes(16,'little')
                    norm+=abs(x)
        return mpz(int.from_bytes(pos,'little'))-mpz(int.from_bytes(neg,'little')),norm
    def product(self,a,b):
        x,n=a;y,m=b;bound=n*m;assert bound<self.half
        v=int(x*y+self.bias)
        assert v>=0 and v.bit_length()<=128*self.n
        return np.frombuffer(v.to_bytes(16*self.n,'little'),dtype='<u8').reshape(2*self.p+1,self.block,2),bound
    def residual(self,cs,H,shell_cut=None):
        s=self.s
        for c in cs:s.check(c)
        packed=[self.pack(cs,i) for i in range(3)]
        products={(i,j):self.product(packed[i],packed[j]) for i in range(3) for j in range(i,3)}
        full=[[[int(x) for x in v.ravel()] for v in np.pad(c,s.pad)] for c in cs]
        zero=[[0]*self.block for _ in range(3)]
        norms=[];shell_rows=[];energy_rows=[]
        for d in range(2*self.p+1):
            tensors={}
            for ij,(words,bound) in products.items():
                vals=[int(lo)+((int(hi)-(1<<63))<<64) for lo,hi in words[d]]
                assert max(map(abs,vals),default=0)<=bound
                tensors[ij]=vals
            curr=full[d] if d<=self.p else zero
            nxt=full[d+1] if d<self.p else zero
            total=0;modes=0;bands=[0]*(shell_cut+1) if shell_cut is not None else None;energy_sq=0
            for ix,(k,a) in enumerate(zip(s.coords,s.full_k2)):
                if not a:
                    assert all(curr[i][ix]==nxt[i][ix]==0 for i in range(3))
                    continue
                n=[sum(k[j]*tensors[min(i,j),max(i,j)][ix] for j in range(3)) for i in range(3)]
                dp=sum(k[i]*n[i] for i in range(3))
                sq=0
                for i in range(3):
                    derivative=D*H*(d+1)*nxt[i][ix]
                    viscous=D*a*curr[i][ix]
                    num=a*(derivative+viscous)-a*n[i]+k[i]*dp
                    assert type(num) is int
                    sq+=num*num
                if sq:
                    modes+=1
                    total+=root_up(sq,D**4*a**3)
                    if bands is not None:
                        v=root_up(sq,D**4*a**2)
                        bands[min(shell_cut,math.isqrt(a-1))]+=v
                        energy_sq+=v*v
            norms.append((F(total,P),modes))
            if bands is not None:
                shell_rows.append(tuple(F(v,P) for v in bands))
                energy_rows.append(F(root_up(energy_sq,P*P),P))
        V=sum(s.norms(c,D,False) for c in cs)
        if shell_cut is not None:return V,norms,shell_rows,energy_rows
        return V,norms
    def control(self):
        s=self.s;s.control()
        u=s.initial(F(1,10),'shear')
        cs=[u]+[np.zeros_like(u) for _ in range(self.p)]
        V,R=self.residual(cs,64)
        assert V==F(1,10) and R[0][0]==F(1,10) and all(x==0 for x,n in R[1:])
        u=s.initial(F(1,2),'cyclic')
        cs,end=self.candidate(u,32)
        V,R=self.residual(cs,32)
        assert R[0][0]==0, R[0]
        print('NS_DB08_CONTROL exact constant shear and first Taylor coefficient: PASS',flush=True)

def step(y,V,coeff,h):
    cap=y+F(1,100);d=1-cap/2
    if d<=0:return None
    q=V-d if V<=2*d else V*V/(4*d)
    qp=max(F(0),q)
    if h*qp>=1:return None
    I=h*sum(v/(j+1) for j,v in enumerate(coeff))
    Y=up((y+I)/(1-h*qp))
    if Y>=cap:return None
    assert Y>=y and (1-h*qp)*Y>=y+I and cap<2
    return Y,cap,q,I

def run(a):
    s=Taylor(a.K,a.order);s.control()
    b=s.s.initial(F(a.ratio),a.case);y=F(0);t=F(0);T=F(a.T)
    best=s.s.norms(b,D,True);status='STRICT_ENTRY' if best<2 else 'BOUND_INCONCLUSIVE'
    trace=[];reject=0;H=a.H
    while t<T and status!='STRICT_ENTRY' and len(trace)<a.maxsteps:
        while t+F(1,H)>T:H*=2
        accepted=False
        for _ in range(5):
            h=F(1,H)
            try:
                cs,end=s.candidate(b,H);V,rows=s.residual(cs,H)
            except ArithmeticError:
                H*=2;reject+=1;continue
            R=[v for v,n in rows];val=step(y,V,R,h)
            if val is None:
                H*=2;reject+=1;continue
            Y,cap,q,I=val;t+=h;x=s.s.norms(end,D,True)+Y
            row=dict(t=str(t),h=str(h),old_error=str(y),error=str(Y),cap=str(cap),q=str(q),V=str(V),residual_sup=str(sum(R)),residual_integral=str(I),residual_coeff=[str(v) for v in R],residual_modes=[n for v,n in rows],total_Xminus=str(x))
            trace.append(row);y=Y;b=end;best=min(best,x);accepted=True
            if len(trace)%8==0 or x<2:print('NS_DB08_STEP',json.dumps(row),flush=True)
            if x<2:status='STRICT_ENTRY'
            if H>a.H and len(trace)%8==0:H//=2
            break
        if not accepted:break
    return dict(case=a.case,ratio=a.ratio,K=a.K,order=a.order,H=a.H,status=status,time=str(t),best_upper=str(best),best_decimal=float(best),error=str(y),rejected=reject,accepted=len(trace),trace=trace,universal_regularity='UNKNOWN',registered_nhc_certificate=False)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--case',choices=('shear','cyclic'),default='cyclic');p.add_argument('--ratio',required=True)
    p.add_argument('--K',type=int,required=True);p.add_argument('--order',type=int,required=True);p.add_argument('--H',type=int,required=True)
    p.add_argument('--T',default='3');p.add_argument('--maxsteps',type=int,default=800);p.add_argument('--out',type=Path,default=Path('ns_db08.json'));a=p.parse_args()
    assert 2<=a.K<=8 and 2<=a.order<=5 and a.H>=32 and a.H&(a.H-1)==0 and F(a.T).denominator==1
    r=run(a);a.out.write_text(json.dumps(r,indent=2));print('NS_DB08_SUMMARY',json.dumps({k:v for k,v in r.items() if k!='trace'}),flush=True)
