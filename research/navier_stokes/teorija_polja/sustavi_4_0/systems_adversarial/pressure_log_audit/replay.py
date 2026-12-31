"""One actual Galerkin history with full Poisson pressure and signed log ledger."""
import sys, json
from pathlib import Path
import numpy as np
from scipy import fft
from scipy.interpolate import CubicHermiteSpline,CubicSpline
from scipy.optimize import brentq
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'theta'))
from evolve import Box,initial,cases,nu,end,cross,dot

ss=-1/6;th=93/400;d=269/300;gam=454/269;ell=219/6725;eta=8/225;beta=149/25
kk=5+2*ss; coef=4*(beta-d)*nu**2

class Audit:
    def __init__(self,b,shift):
        self.b=b
        dz,dy,dx=b.depth,b.m,b.k
        self.shape=tuple(fft.next_fast_len(6*i+1,real=True) for i in (dz,dy,dx))
        nz,ny,nx=self.shape
        self.inds=np.ix_(np.arange(-dz,dz+1)%nz,np.arange(-dy,dy+1)%ny,np.arange(dx+1))
        z,y,x=np.ogrid[tuple(slice(n) for n in (nz,ny,nx//2+1))]
        z=np.where(z<=nz//2,z,z-nz);y=np.where(y<=ny//2,y,y-ny)
        self.w=[x,y,z];self.L=dot(self.w,self.w);self.invL=1/np.maximum(1,self.L)
        self.phase=np.exp(2j*np.pi*shift*(x/nx+y/ny+z/nz))
        self.mult=np.where((x==0)|((nx%2==0)&(x==nx//2)),1.,2.)
    def inv(self,v):
        a=np.zeros((3,)+self.L.shape,complex)
        a[(slice(None),)+self.inds]=v*self.phase[(self.inds)]
        return fft.irfftn(a,s=self.shape,axes=(-3,-2,-1),norm='forward')
    def ft(self,v):return fft.rfftn(v,axes=(-3,-2,-1),norm='forward')
    def inv_full(self,v):return fft.irfftn(v,s=self.shape,axes=(-3,-2,-1),norm='forward')
    def norm2(self,a):return float(np.sum(self.mult*dot(a.conj(),a).real))
    def measure(self,u,du):
        U=self.inv(u);curlhat=1j*cross(self.b.w,u);O=self.inv(curlhat)
        gu=np.array([self.inv(1j*k*u) for k in self.b.w]).swapaxes(0,1)
        go=np.array([self.inv(1j*k*curlhat) for k in self.b.w]).swapaxes(0,1)
        S=(gu+gu.swapaxes(0,1))/2;Y=(go+go.swapaxes(0,1))/2
        t=np.array([cross(U,S[:,j]) for j in range(3)]).swapaxes(0,1)
        t=(t+t.swapaxes(0,1))/2
        uo=dot(U,O)
        H=np.array([[.5*(U[i]*O[j]+O[i]*U[j])-(uo/3 if i==j else 0)
                     for j in range(3)] for i in range(3)])
        C=t+ss*H
        Jt=np.sum((C+kk*nu*Y)**2,axis=(0,1)).mean()
        W=np.mean(uo**2)
        Dcal=8*th*Jt+eta*W
        q=dot(U,U)*U
        qh=self.ft(q)
        qpot=np.array([k*self.invL*dot(self.w,qh) for k in self.w])
        B=self.norm2(qpot);K=self.norm2(qh-qpot)
        chi=B*K/(B+K) if B+K>0 else 0
        e=dot(U,U)/2; L4=np.mean(e*e)
        g=np.einsum('i...,ij...->j...',U,gu,optimize=True)
        G=np.mean(dot(g,g))
        c=np.einsum('j...,ij...->i...',U,gu,optimize=True)
        chat=self.ft(c)
        bhat=-np.array([k*self.invL*dot(self.w,chat) for k in self.w])
        pressure=self.inv_full(bhat)
        Ffull=-c-pressure
        J=-np.mean(dot(q,pressure));v=-c-gam*g
        vn=np.mean(dot(v,v))
        Lu=self.inv(self.b.L*u); A=np.mean(dot(Lu,Lu));P=-np.mean(dot(c,Lu))
        Z=np.mean(np.sum(gu*gu,axis=(0,1)))/2
        Phi=L4+coef*Z
        rhs=(J-d*nu*vn-ell*nu*G-nu*Dcal)/Phi
        Fg=self.inv(du+nu*self.b.L*u)
        defect=np.mean(dot(q,Fg-Ffull))
        derivative=(np.mean(dot(q,self.inv(du)))+coef*np.mean(dot(Lu,self.inv(du))))/Phi
        # Full generalized square independent of the log identity.
        DD=np.mean(dot(q,Lu))
        square=8*th*np.mean(np.sum(C*C,axis=(0,1)))+d*np.mean(dot(Ffull,Ffull))+eta*W+d*np.mean(dot(pressure-gam*g,pressure-gam*g))+ell*G
        rr=derivative-rhs-defect/Phi
        return [Z,P-nu*A,L4,Phi,J,G,chi,Dcal,vn,(J-d*nu*vn)/Phi,
                nu*G/Phi,nu*Dcal/Phi,defect/Phi,derivative,rhs,rr,DD-square,
                np.sqrt(np.mean(dot(Fg-Ffull,Fg-Ffull))),K,B,W]

def run(name):
    k,m,z,h=cases['B' if name=='shift' else name]
    b=Box(k,m,nu,.37 if name=='shift' else 0,depth=z)
    u=initial(Box(k,m,nu,depth=z)); audit=Audit(b,.37 if name=='shift' else 0)
    rows=[];sample=round(.05/h)
    for i in range(round(end/h)+1):
        du=b.rhs(u)
        if i%sample==0:
            rows.append([i*h,*audit.measure(u,du)])
            if i%(10*sample)==0:print(name,round(i*h,3),flush=True)
        if i<round(end/h):u=b.step(u,du,h)
    head='t Z Y L4 Phi J G chi Dcal v2 a b c defect logderiv rhs residual square_err full_res K B W'.split()
    a=np.array(rows);assert np.isfinite(a).all()
    np.savetxt(here/(name+'.csv'),a,delimiter=',',header=','.join(head),comments='')
    t,Z,Y=a[:,:3].T; interpol=CubicHermiteSpline(t,Z,Y);start=0.; records=[]
    for j in range(3):
        R=2**j*Z[0];hit=np.flatnonzero(Z>=2*R)[0]
        stop=brentq(lambda x:interpol(x)-2*R,t[hit-1],t[hit])
        values={name:float(CubicSpline(t,a[:,i]).integrate(start,stop)) for i,name in enumerate(head) if name in ['a','b','c','defect','logderiv','rhs']}
        phi=CubicSpline(t,a[:,4]);values.update(j=j,start=float(start),end=float(stop),
              log_change=float(np.log(phi(stop)/phi(start))),
              minus_returns=int(np.sum((t>=start)&(t<=stop)&(Y<0))),
              pressure_sign_changes=int(np.sum(np.diff(np.sign(a[(t>=start)&(t<=stop),5]))!=0)))
        values['log_closure']=values['log_change']-values['a']+ell*values['b']+values['c']-values['defect']
        records.append(values);start=stop
    out={'case':name,'dt':h,'native_shape':list(b.shape),'audit_shape':list(audit.shape),'sample_dt':.05,
         'max_abs_pointwise_closure':float(np.max(abs(a[:,16]))),
         'max_abs_square_error':float(np.max(abs(a[:,17]))),
         'max_full_NS_residual':float(np.max(a[:,18])),
         'min_J':float(np.min(a[:,5])),'max_J':float(np.max(a[:,5])),
         'min_a':float(np.min(a[:,10])),'max_a':float(np.max(a[:,10])),
         'records':records}
    (here/(name+'.json')).write_text(json.dumps(out,indent=2)+'\n')
    print(name,'DONE',out['max_abs_pointwise_closure'],out['max_full_NS_residual'],flush=True)

if __name__=='__main__':
    for n in sys.argv[1:] or ['B','half','C','shift']:run(n)
