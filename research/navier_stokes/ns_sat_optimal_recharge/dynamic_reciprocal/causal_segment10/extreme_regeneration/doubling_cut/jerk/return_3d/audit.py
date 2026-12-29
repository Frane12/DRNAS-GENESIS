import os,sys,json,time,glob
import numpy as np
from scipy.interpolate import CubicHermiteSpline
from scipy.integrate import simpson
from scipy.optimize import brentq
from run import NU,b,c1,c2,grid,fft,inv,cross,curl,proj,rhs
def surf(a,k,k2,cut):
    u=inv(a); om=inv(curl(a,k)); v=proj(fft(cross(u,om)),k,k2)*cut-NU*k2*a
    j=proj(fft(cross(inv(v),om)+cross(u,inv(curl(v,k)))),k,k2)*cut-NU*k2*v
    return v,j
class Lane:
    def __init__(self,tag):
        self.tag=tag;self.cfg=json.load(open(tag+'/config.json'));self.shape=tuple(self.cfg['shape']);self.k,self.k2,self.cut=grid(self.shape);self.N=np.prod(self.shape)
        self.paths=sorted(glob.glob(tag+'/state*.npz'));self.hist=np.loadtxt(tag+'/history.csv',delimiter=',',skiprows=1)
        self.ts=self.hist[:,0]; self.Z=CubicHermiteSpline(self.ts,self.hist[:,1],self.hist[:,2]);self.U=CubicHermiteSpline(self.ts,self.hist[:,3],-2*NU*self.hist[:,1]);self.z0=self.hist[0,1];self.u0=self.hist[0,3]
        # split at extrema and first passes of previous records
        roots=self.Z.derivative().roots(extrapolate=False);roots=[r for r in roots if 1e-8<r<self.ts[-1]-1e-8]
        end=self.ts[-1]; points=[0.]+roots+[end]; pieces=[]; M=self.z0
        for a,b0 in zip(points,points[1:]):
            inc=self.Z(b0)>self.Z(a)
            if inc and self.Z(b0)>M+1e-8:
                r=a if abs(self.Z(a)-M)<1e-8 else brentq(lambda x:self.Z(x)-M,a,b0)
                if r>a+1e-9:pieces.append((a,r,False,M))
                pieces.append((r,b0,True,M));M=max(M,float(self.Z(b0)))
            else:pieces.append((a,b0,False,M))
        self.pieces=pieces
        print(tag,'pieces',pieces,flush=True)
    def state(self,t):
        i=np.argmin(abs(self.ts-t)); N=self.N
        def read(i):
            a=np.zeros((3,*self.shape),complex);a[:,self.cut]=np.load(self.paths[i])['ah']*N;return a
        if abs(self.ts[i]-t)<1e-10:return read(i)
        l=np.searchsorted(self.ts,t)-1;r=l+1;a=read(l);bb=read(r);h=self.ts[r]-self.ts[l];x=(t-self.ts[l])/h
        av=rhs(a,self.k,self.k2,self.cut);bv=rhs(bb,self.k,self.k2,self.cut)
        return (2*x**3-3*x*x+1)*a+h*(x**3-2*x*x+x)*av+(-2*x**3+3*x*x)*bb+h*(x**3-x*x)*bv
def diag(lane,t,rec,M0,shape,shift):
    a=lane.state(t);v,j=surf(a,lane.k,lane.k2,lane.cut)
    k,k2,_=grid(shape);N=np.prod(shape);kn=np.array([np.broadcast_to(z,lane.shape)[lane.cut].astype(int) for z in lane.k]); idx=tuple(kn[i]%shape[i] for i in range(3));phase=np.exp(2j*np.pi*sum(kn[i]*shift[i]/shape[i] for i in range(3)))
    def pad(z):
        d=np.zeros((3,*shape),complex);d[(slice(None),*idx)]=z[:,lane.cut]*N/lane.N*phase;return d
    uh,vh,jh=map(pad,(a,v,j))
    u,vv,jj=map(inv,(uh,vh,jh))
    def grad(h):return np.array([inv(1j*ki*h) for ki in k]) # direction, component
    du,dv,dj=map(grad,(uh,vh,jh))
    def conv(x,dy):return np.einsum('i...,ij...->j...',x,dy,optimize=False)
    G=conv(u,du);Gt=conv(vv,du)+conv(u,dv);C=conv(vv,dv);Gtt=conv(jj,du)+conv(u,dj)+2*C
    g=np.sqrt(np.sum(G*G,axis=0));e=G/np.where(g>0,g,1)
    gt=np.sum(e*Gt,axis=0);gt2=np.sum(Gt*Gt,axis=0)
    Z=float(lane.Z(t));Zp=float(lane.Z.derivative()(t));U=float(lane.U(t));X=(Z if rec else M0)/lane.z0; X=max(1.,X); y=Z/lane.z0;z=1+y;w=1/(1+np.log(X));wx=Zp/Z if rec else 0
    f1=c1*X**.4;f2=c2*(lane.u0/U)**.25;F=f1*z+f2*z**1.25;bar=f1*(1+X)+f2*(1+X)**1.25
    Fp=.4*f1*z*wx+(f1+1.25*f2*z**.25)*Zp/lane.z0+f2*z**1.25*NU*Z/(2*U)
    bp=.4*f1*(1+X)*wx+(f1+1.25*f2*(1+X)**.25)*X*wx+f2*(1+X)**1.25*NU*Z/(2*U)
    mask=g>F;lb=np.maximum(np.log((g+b)/(bar+b)),0);l=np.maximum(np.log((g+b)/(F+b)),0);phi=e*l;hf=np.mean(np.maximum(g-F,0))/(F+b)
    A=np.mean(gt*l);Qrad=np.mean(mask*gt**2/(g+b));Qang=np.mean(l*np.maximum(gt2-gt*gt,0)/np.where(g>0,g,1))
    Qt=Qrad+Qang; Mt=Fp/(F+b)*np.mean(mask*gt);Qrel=np.mean(mask*(gt-(g+b)*Fp/(F+b))**2/(g+b))+Qang
    JV=-np.mean(np.sum((Gtt-2*C)*phi,axis=0));Cv=np.mean(np.sum(C*phi,axis=0))
    E=np.mean((g+b)*l-np.maximum(g-F,0));Eb=np.mean((g+b)*lb-np.maximum(g-bar,0))
    # full pressure derivative via Poisson; retain Galerkin leakage in comparison
    src=2*np.einsum('ij...,ji...->...',du,dv,optimize=False);pt=fft(src)/np.where(k2==0,1,k2);pt[0,0,0]=0
    gradpt=np.array([inv(1j*ki*pt) for ki in k]);Lv=inv(k2*vh)
    direct_force=-np.mean(np.sum((jj+NU*Lv+gradpt)*phi,axis=0))
    force_res=np.sqrt(np.mean(np.sum((Gt+jj+NU*Lv+gradpt)**2,axis=0)))
    prsrc=np.einsum('ij...,ji...->...',du,du,optimize=False);p=fft(prsrc)/np.where(k2==0,1,k2);p[0,0,0]=0;pressure_rms=np.sqrt(np.mean(inv(p)**2))
    # quadrature grids support G Fourier products without aliasing (per frozen n).
    Gh=fft(G);dg=grad(Gh);gg=np.sum(dg*e[None],axis=1);ang=np.maximum(np.sum(dg*dg,axis=(0,1))-np.sum(gg*gg,axis=0),0)/np.where(g>0,g*g,1)
    Dr=NU*np.mean(mask*np.sum(gg*gg,axis=0)/(g+b));Da=NU*np.mean(g*l*ang);dF=Dr+Da/4
    R=Gt+conv(u,dg)+NU*inv(k2*Gh);sig=np.sum(e*R,axis=0);N=NU*g*ang
    K=lb*(sig-.75*N)-bp/(bar+b)*np.maximum(g-bar,0)+NU*((g>F)&(g<=bar))*np.sum(gg*gg,axis=0)/(g+b)+(l-lb)*N/4
    m=np.minimum(np.maximum(K,0),NU*np.sqrt(lane.z0/lane.u0)*g**1.5/np.sqrt(Z));pm=np.mean(m)
    row=dict(t=t,Z=Z,Zp=Zp,U=U,X=X,w=w,F=F,Fp=Fp,hf=hf,A=A,Qt=Qt,Qrel=Qrel,Mt=Mt,JV=JV,Cv=Cv,E=E,Eb=Eb,dF=dF,pm=pm,K=np.mean(K),force=direct_force,force_res=force_res,pressure=pressure_rms,mem=E*w*w*wx,
             off_energy=(np.mean(np.sum(u*u,axis=0))-U),Z_defect=np.mean(np.sum(du*du,axis=(0,1)))-Z)
    return row
def run(tag,shape,shift,stride,label):
    lane=Lane(tag);rows=[];tt=time.time()
    for no,(lo,hi,rec,M) in enumerate(lane.pieces):
        ts=lane.ts[::stride];ts=np.unique(np.r_[lo,ts[(ts>lo+1e-10)&(ts<hi-1e-10)],hi])
        for t in ts:
            row=diag(lane,float(t),rec,M,shape,shift);row.update(panel=no,record=rec);rows.append(row)
        print(label,no,len(rows),round(time.time()-tt,1),flush=True)
        json.dump(rows,open(label+'.json','w'))
    return rows
if __name__=='__main__':
    tag,lab=sys.argv[1:3];shape=tuple(map(int,sys.argv[3:6]));shift=tuple(map(float,sys.argv[6:9]));stride=int(sys.argv[9]);run(tag,shape,shift,stride,lab)
