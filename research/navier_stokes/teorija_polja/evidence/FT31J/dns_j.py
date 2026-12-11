#!/usr/bin/env python3
"""Full dealiased periodic 3D NS, FT31H initial data, tangent and tube diagnostics.
Numerical Galerkin evidence only; not R3 proof or interval certificate.
"""
import argparse,json,os,time
from pathlib import Path
import numpy as np
import scipy.fft as fft

def run(n,dt,H,nu,output):
    start=time.monotonic(); dx=2*np.pi/n; x=np.arange(n)*dx
    X,Y,Z=np.meshgrid(x,x,x,indexing='ij',sparse=True)
    f=fft.fftfreq(n,1/n); fz=fft.rfftfreq(n,1/n)
    K=np.array(np.meshgrid(f,f,fz,indexing='ij')); k2=np.sum(K*K,axis=0); ik2=np.divide(1.,k2,out=np.zeros_like(k2),where=k2>0)
    mask=np.max(abs(K),axis=0)<n/3; weights=np.ones(len(fz)); weights[1:-1]=2
    def F(a): return fft.rfftn(a,axes=(-3,-2,-1),workers=2)
    def inv(a): return fft.irfftn(a,s=(n,n,n),axes=(-3,-2,-1),workers=2)
    def cross(a,b): return np.array([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
    def curl(a): return 1j*cross(K,a)
    def proj(a): return (a-K*np.sum(K*a,axis=0)*ik2)*mask
    def ip(a,b): return float(np.sum((a.conj()*b).real*weights)/n**6)
    def nl(a): return proj(F(cross(inv(a),inv(curl(a)))))
    def rhs(a): return nl(a)-nu*k2*a
    A=1.5; comps=((1,2.,1.45),(3,2.,.74),(4,8.,.48),(7,.5,.68))
    V=proj(F(np.stack(np.broadcast_arrays(A*np.sin(Y)+0*Z,0*X+0*Y+0*Z,sum(b*np.cos(k*X+a*np.sin(Y)) for k,a,b in comps)))))
    W=proj(F(np.stack(np.broadcast_arrays(np.sin(Z)+0*X+0*Y,np.sin(X)+0*Y+0*Z,np.sin(Y)+0*X+0*Z))))
    V=proj(V+.01*np.sqrt(ip(V,V)/ip(W,W))*W)
    edges=(0,4,8,16,24,32,1e9)
    def diag(v,t):
        N=nl(v); d=N-nu*k2*v; D=proj(F(cross(inv(d),inv(curl(v)))+cross(inv(v),inv(curl(d)))))
        G=ip(curl(v),curl(v)); P=ip(k2*v,k2*v); I=ip(k2*v,N); E=ip(v,v)/2
        Id=ip(k2*d,N)+ip(k2*v,D); Pd=2*ip(k2*v,k2*d); Fd=Id-nu*Pd
        h=1e-5/max(1.,np.sqrt(ip(d,d)))
        def net(a): return ip(k2*a,nl(a))-nu*ip(k2*a,k2*a)
        fd=(net(v+h*d)-net(v-h*d))/(2*h)
        transfer=[]; diss=[]
        for lo,hi in zip(edges,edges[1:]):
            sel=(k2>=lo**2)&(k2<hi**2)
            transfer.append(2*ip(k2*v*sel,N));diss.append(2*nu*ip(k2*v*sel,k2*v))
        tubes=[]
        for axis in (0,1,2):
            for kap in (1,2,4):
                low=v*((k2-K[axis]**2)<=kap**2); w=v-low
                Gw=ip(curl(w),curl(w)); Pw=ip(k2*w,k2*w); Iw=ip(k2*w,nl(w))
                vm=float(np.sum(np.sqrt(np.sum(abs(low)**2,axis=0))*weights)/n**3)
                L=float(np.sum(np.sqrt(k2*np.sum(abs(low)**2,axis=0))*weights)/n**3)
                bnd=vm*(np.sqrt(G*P)+np.sqrt(Gw*P)+2*np.sqrt(Gw*Pw))
                coarse=4*vm*np.sqrt(G*P)
                tubes.append(dict(axis=axis,kappa=kap,Gw=Gw,Pw=Pw,Iw=Iw,f=Gw/G,vm=vm,L=L,cross=abs(I-Iw),bound=bnd,coarse=coarse,old=3*L*G,defect=abs(I-Iw)-bnd))
        row=dict(t=t,E=E,G=G,P=P,I=I,F=I-nu*P,Iprime=Id,Pprime=Pd,Fprime=Fd,Fprime_fd=fd,fd_defect=abs(fd-Fd),energy_defect=abs(ip(v,N)),enstrophy_defect=abs(sum(transfer)-2*I),diss_defect=abs(sum(diss)-2*nu*P),div=float(np.max(abs(np.sum(K*v,axis=0)))/n**3),shell_transfer=transfer,shell_diss=diss,tubes=tubes)
        assert max(a['defect'] for a in tubes)<1e-9*max(1.,abs(I));assert row['enstrophy_defect']<1e-9*max(1.,abs(I))
        return row
    steps=round(H/dt); dt=H/steps; stride=max(1,round(.1/dt));rows=[]
    output=Path(output); output.parent.mkdir(parents=True,exist_ok=True)
    with open(output.with_suffix('.jsonl'),'w',buffering=1) as stream:
        def record(t):
            row=diag(V,t);rows.append(row);stream.write(json.dumps(row)+'\n')
            if 8.8-1e-9<=t<=9.5+1e-9: np.savez_compressed(output.parent/f'{output.stem}_t{t:.5f}.npz',V=V,t=t,n=n,dt=dt,nu=nu)
        record(0.)
        for i in range(steps):
            a=rhs(V); b=rhs(V+dt*a/2); c=rhs(V+dt*b/2); d=rhs(V+dt*c);V=proj(V+dt*(a+2*b+2*c+d)/6)
            if (i+1)%stride==0 or i+1==steps: record((i+1)*dt)
            if (i+1)%max(1,round(1/dt))==0: print('t',round((i+1)*dt,5),'N',n,'elapsed',round(time.monotonic()-start,1),flush=True)
    result=dict(n=n,dt=dt,H=H,nu=nu,normalization='volume average',scope='T3 Galerkin floating point, no interval certification',edges=edges,rows=rows)
    output.write_text(json.dumps(result,indent=2)); print('complete',n,dt,H,'samples',len(rows),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--n',type=int,required=True);p.add_argument('--dt',type=float,required=True);p.add_argument('--T',type=float,required=True);p.add_argument('--nu',type=float,default=.003);p.add_argument('--out',required=True);a=p.parse_args();run(a.n,a.dt,a.T,a.nu,a.out)
