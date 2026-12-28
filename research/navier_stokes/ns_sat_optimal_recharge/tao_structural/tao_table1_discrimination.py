#!/usr/bin/env python3
"""Tao local cascade (4.1), arXiv:1402.0290v3, equation-consistent Table 1.
Finite periodic Galerkin experiment; not the theorem's infinite cascade.
"""
import argparse,json,math,hashlib
import numpy as np
from scipy import fft
from scipy.integrate import trapezoid
from collections import defaultdict
from fractions import Fraction
def coefficients(K,eps,gamma,literal=False):
    a=eps**-2; b=eps; c=eps**2*math.exp(-K**10); d=K**10/eps; e=gamma**2.5*K
    c2=eps**2*math.exp(-K**-10) if literal else c
    c3=eps**2*math.exp(K**-10) if literal else c
    return [(3,4,1,0,0,0,-a/2),(4,3,1,0,0,0,-a/2),(1,3,4,0,0,0,a/2),(3,1,4,0,0,0,a/2),
            (1,2,1,0,0,0,-b/2),(2,1,1,0,0,0,-b/2),(1,1,2,0,0,0,b),
            (1,3,1,0,0,0,-c/2),(3,1,1,0,0,0,-c2/2),(1,1,3,0,0,0,c3),
            (3,3,2,0,0,0,-d),(2,3,3,0,0,0,d/2),(3,2,3,0,0,0,d/2),
            (4,4,1,0,0,1,e),(1,4,4,1,0,0,-e/2),(4,1,4,0,1,0,-e/2)]
def symbolic_audit():
    # Five complete unordered triples, each associated with one positive symbolic coefficient.
    # a=eps^-2,b=eps,c=eps^2 exp(-K^10),d=eps^-1 K^10,e=gamma^2.5 K.
    groups={'a':[-Fraction(1,2),-Fraction(1,2),Fraction(1,2),Fraction(1,2)],'b':[-Fraction(1,2),-Fraction(1,2),Fraction(1)],'c':[-Fraction(1,2),-Fraction(1,2),Fraction(1)],'d':[-Fraction(1),Fraction(1,2),Fraction(1,2)],'e':[Fraction(1),-Fraction(1,2),-Fraction(1,2)]}
    return {k:str(sum(v)) for k,v in groups.items()}
def audit(rows):
    a=defaultdict(list); b={}
    for i,j,k,x,y,z,c in rows:
        a[tuple(sorted([(i,x),(j,y),(k,z)]))].append(c)
        b[i,j,k,x,y,z]=c
    return dict(cubic_monomial_defects={str(k):math.fsum(v) for k,v in a.items()},
                max_symmetry_defect=max(abs(c-b[j,i,k,y,x,z]) for i,j,k,x,y,z,c in rows))
class Solver:
    def __init__(self,N,dk,eps0=.4,K=1.2,eps=.25,nu=.001,ns=2,mixed=False,h0=None):
        self.mixed=mixed;self.h0=h0;self.N=N;self.dk=dk;self.V=(2*math.pi/dk)**3;self.g=1+eps0;self.nu=nu;self.ns=ns
        self.rows=coefficients(K,eps,self.g)
        f=fft.fftfreq(N)*N*dk
        self.k=np.meshgrid(f,f,f,indexing='ij',sparse=True)
        self.l=sum(x*x for x in self.k);self.li=np.divide(1,self.l,out=np.zeros_like(self.l),where=self.l>0)
        self.mask=np.logical_and.reduce(np.broadcast_arrays(*(abs(x)<N*dk/3 for x in self.k)))
        self.mask &= self.l>0
        self.packet={}
        dirs=np.array([[1,0,0],[0,1,0],[0,0,1],[1,1,1]],float)
        dirs/=np.linalg.norm(dirs,axis=1)[:,None]
        pols=np.array([[0,1,0],[0,0,1],[1,0,0],[1,-1,0]],float)
        for n in range(ns):
            g=self.g**n
            for i,(dire,p) in enumerate(zip(dirs,pols),1):
                # exact continuous packet support B(c,r) union B(-c,r) within (1,1+eps0/2).
                # sample dilation g^-3/2 times same bump; renormalise finite projected packet in L2.
                c=g*(1+eps0/4)*dire;rad=g*eps0*.225
                r2p=sum(((self.k[j]-c[j])/rad)**2 for j in range(3));r2m=sum(((self.k[j]+c[j])/rad)**2 for j in range(3))
                r2=np.minimum(r2p,r2m);sel=r2<1
                if np.any(sel&~self.mask):raise ValueError('packet truncated by Galerkin cutoff')
                idx=np.where(sel);ks=np.stack([np.broadcast_to(k,self.l.shape)[idx] for k in self.k])
                vv=p[:,None]-ks*np.sum(ks*p[:,None],axis=0)/np.sum(ks**2,axis=0)
                vv*=np.exp(1-1/(1-r2[idx]))/g**1.5
                if vv.size==0:raise ValueError('unresolved packet')
                vv/=math.sqrt(self.V*np.sum(vv**2))
                self.packet[i,n]=(idx,vv)
        seen=set()
        for idx,vv in self.packet.values():
            pts=set(zip(*idx))
            assert not seen.intersection(pts),'packet overlap'
            seen.update(pts)
    def inner(self,a,b,l=1):return float(self.V*np.sum(np.real(np.conj(a)*b)*l))
    def inv(self,a):return fft.ifftn(a,axes=(-3,-2,-1),norm='forward',workers=2).real
    def fr(self,a):return fft.fftn(a,axes=(-3,-2,-1),norm='forward',workers=2)
    def initial(self):
        u=np.zeros((3,self.N,self.N,self.N),complex)
        amps=np.array([.8,.2,.4,.4]) if self.mixed else np.array([1.,0.,0.,0.]);amps/=np.linalg.norm(amps)
        for i,amp in enumerate(amps,1):
            idx,v=self.packet[i,0];u[:,idx[0],idx[1],idx[2]]=amp*v
        return u
    def C(self,u):
        X={a:self.V*np.sum(u[:,idx[0],idx[1],idx[2]].real*v) for a,(idx,v) in self.packet.items()}
        y=defaultdict(float)
        for n in range(self.ns):
            for i,j,k,x,z,w,c in self.rows:
                # complete monomial retained or dropped together at finite cutoff
                if all(t in X for t in ((i,n+x),(j,n+z),(k,n+w))):
                    y[k,n+w]+=self.g**(2.5*n)*c*X[i,n+x]*X[j,n+z]
        out=np.zeros_like(u)
        for a,b in y.items():
            idx,v=self.packet[a];out[:,idx[0],idx[1],idx[2]]=b*v
        return out
    def physical(self,u):
        v=self.inv(u)
        ph=np.zeros(self.l.shape,complex);a=np.zeros_like(u)
        for i in range(3):
            for j in range(i,3):
                uv=self.fr(v[i]*v[j])
                ph-=(1 if i==j else 2)*self.k[i]*self.k[j]*uv
                a[i]-=1j*self.k[j]*uv
                if i!=j:a[j]-=1j*self.k[i]*uv
        ph*=self.li
        return (a-1j*np.array([k*ph for k in self.k]))*self.mask,ph
    def rhs(self,u,model):
        if model=='NS':f,_=self.physical(u)
        else:f=self.C(u)
        return f-self.nu*self.l*u
    def step(self,u,h,model):
        a=self.rhs(u,model);b=self.rhs(u+h*a/2,model);c=self.rhs(u+h*b/2,model);d=self.rhs(u+h*c,model)
        return u+h*(a+2*b+2*c+d)/6
    def diag(self,u,M,Z0,h0,t,model):
        B,ph=self.physical(u);C=self.C(u);F=C-B
        U=self.inner(u,u);Z=self.inner(u,u,self.l);A=self.inner(u,u,self.l**2)
        M=max(M,Z);w=1/(1+math.log(M/Z0));h=h0*(M/Z0)**.25
        v=self.inv(u);s=np.sqrt(np.sum(v*v,axis=0));e=np.maximum(s-h,0);fac=np.divide(e*e,s,out=np.zeros_like(s),where=s>0)
        q=fac*v;qhat=self.fr(q);
        P=float(self.V*np.sum(np.real(np.conj(qhat)*(-1j*np.array([k*ph for k in self.k])))))
        G=np.zeros_like(s);R=np.zeros_like(s)
        for j in range(3):
            du=self.inv(1j*self.k[j]*u);ds=np.sum(v*du,axis=0);ds=np.divide(ds,s,out=np.zeros_like(ds),where=s>0)
            G+=np.sum(du**2,axis=0);R+=ds**2
        S=float(self.V*np.mean(e**3)/3);J=float(self.V*np.mean(e**2))
        D=self.nu*self.V*np.mean(fac*(G-R)+2*e*R);Dall=self.nu*self.V*np.mean(s*(G+R))
        QF=self.inner(qhat,F);QB=self.inner(qhat,B)
        GC=QB-P;VC=-self.nu*self.inner(qhat,u,self.l)+D
        fv=self.inv(F);local=np.sum(v*fv,axis=0);full_q=s*v
        out=dict(F_energy_abs_local=float(self.V*np.mean(abs(local))),F_cubic_work=float(self.V*np.mean(np.sum(full_q*fv,axis=0))),t=t,U=U,Z=Z,A=A,M=M,w=w,h=h,S=S,J=J,P=P,D3h=float(D),D3all=float(Dall),Fcritical=QF,GalCorr=GC,viscDef=VC,
                 memcoeff=w*w*S+w*h*J/4,F_energy=self.inner(u,F),F_Z=2*self.inner(u,F,self.l),F_A=2*self.inner(u,F,self.l**2),
                 B_energy=self.inner(u,B),C_energy=self.inner(u,C),B_Z=2*self.inner(u,B,self.l),C_Z=2*self.inner(u,C,self.l),
                 F_norm=math.sqrt(max(0,self.inner(F,F))),divergence=float(np.max(np.abs(sum(self.k[j]*u[j] for j in range(3))))),
                 model=model)
        return out
    def run(self,dt,T,model):
        u=self.initial();Z0=self.inner(u,u,self.l);M=Z0
        h0=float(np.max(np.linalg.norm(self.inv(u),axis=0))*.25) if self.h0 is None else self.h0
        a=[self.diag(u,M,Z0,h0,0.,model)]
        for j in range(round(T/dt)):
            u=self.step(u,dt,model);r=self.diag(u,M,Z0,h0,(j+1)*dt,model);M=r['M'];a.append(r)
        t=np.array([r['t'] for r in a]);lm=np.log([r['M']/Z0 for r in a]);q=lambda key:float(trapezoid([r['w']*r[key] for r in a],x=t))
        BM=float(trapezoid([r['memcoeff'] for r in a],x=lm));R=q('P')-BM;Delta=a[-1]['w']*a[-1]['S']-a[0]['w']*a[0]['S']
        QF=q('Fcritical') if model=='TAO' else 0
        RHS=R-q('D3h')+q('GalCorr')+q('viscDef')+QF
        Ec=float(trapezoid([r['Z'] for r in a],x=t));Amax=max(r['A'] for r in a)
        return dict(model=model,dt=dt,T=T,initial=a[0],final=a[-1],diagnostics=a,initial_sha=hashlib.sha256(self.initial().tobytes()).hexdigest(),
                    P_weighted=q('P'),B_mem=BM,Rsharp=R,D3h_weighted=q('D3h'),F_work_weighted=QF,GalCorr_weighted=q('GalCorr'),viscDef_weighted=q('viscDef'),
                    storage_delta=Delta,storage_closure_defect=Delta-RHS,energy_closure=a[-1]['U']-a[0]['U']+2*self.nu*Ec,
                    record_complete=bool(M>=2*Z0),prefix_b=Ec*Amax**.75/Z0**1.25,prefix_b0=Ec*a[0]['A']**.75/Z0**1.25,
                    prefix_Eclock=Ec,Amax=Amax)
def main():
    p=argparse.ArgumentParser();p.add_argument('--N',type=int,default=64);p.add_argument('--dk',type=float,default=.085);p.add_argument('--dt',type=float,default=.005);p.add_argument('--T',type=float,default=.02);p.add_argument('--full',action='store_true');p.add_argument('--mixed',action='store_true');p.add_argument('--h0',type=float);a=p.parse_args()
    s=Solver(a.N,a.dk,mixed=a.mixed,h0=a.h0)
    z=dict(source='https://arxiv.org/pdf/1402.0290',scope='finite periodic Galerkin sampled packet test; non-theorem parameters',symbolic_cubic_audit=symbolic_audit(),coeff_audit=audit(s.rows),literal_table_audit=audit(coefficients(1.2,.25,1.4,True)),
           N=a.N,dk=a.dk,mixed=a.mixed,fixed_h0=a.h0,nu=s.nu,K=1.2,eps=.25,eps0=.4,scale_count=2,packet_counts={str(k):len(v[0][0]) for k,v in s.packet.items()},runs=[])
    for dt in (a.dt,a.dt/2):
        for model in ('NS','TAO'):
            r=s.run(dt,a.T,model)
            if not a.full:r.pop('diagnostics')
            z['runs'].append(r)
    print(json.dumps(z,indent=2,allow_nan=False))
if __name__=='__main__':main()
