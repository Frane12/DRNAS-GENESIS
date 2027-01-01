import os
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np
from scipy import fft,optimize
import argparse,json,time

def run(N,dt,T,case,nu=.02,sample=.02,peak0=5.,lam0=2.,pad=6):
    n=np.rint(fft.fftfreq(N)*N).astype(int); k=np.array(np.meshgrid(n,n,n,indexing='ij')); k2=np.sum(k*k,axis=0); inv=np.zeros_like(k2,dtype=float); inv[k2>0]=1/k2[k2>0]; K=(N-1)//3; mask=np.max(abs(k),axis=0)<=K
    def I(a): return fft.ifftn(a,axes=(-3,-2,-1),workers=2).real*N**3
    def F(a): return fft.fftn(a,axes=(-3,-2,-1),workers=2)/N**3
    def proj(a): return (a-k*(np.sum(k*a,axis=0)*inv))*mask
    ref=96; x=np.array(np.meshgrid(*([np.arange(ref)*2*np.pi/ref-np.pi]*3),indexing='ij'))
    def loc(center): return (x-np.array(center)[:,None,None,None]+np.pi)%(2*np.pi)-np.pi
    def bump(r,L):
        q=np.sum(r*r,axis=0)/L**2
        return np.exp(-q/np.maximum(1-q,1e-14))*(q<1)
    def impulse(c,width,axis):
        r=loc(c); q=np.sum((r/np.array(width)[:,None,None,None])**2,axis=0)
        return np.array(axis)[:,None,None,None]*np.exp(-q/2)*bump(r,2.95)
    if case=='pulse': V=impulse([.16,-.17,.23],[.62,.76,.83],[1.,.4,-.6])
    elif case=='linear':
        r=loc([.11,-.19,.25]); A=np.array([[-.7,-.6,.25],[.6,-.3,-.4],[.16,.5,1.]])
        ar=np.einsum('ij,jxyz->ixyz',A,r); V=-np.cross(r,ar,axis=0)/3*bump(r,2.85)
    elif case=='linear_smooth':
        r=loc([.11,-.19,.25]); A=np.array([[-.7,-.6,.25],[.6,-.3,-.4],[.16,.5,1.]])
        rs=np.sin(r); ar=np.einsum('ij,jxyz->ixyz',A,rs); V=-np.cross(rs,ar,axis=0)/3*np.exp(np.sum(np.cos(r)-1,axis=0)/.9**2)
    elif case in ('irregular','exact'):
        V=impulse([-.55,.1,.24],[.65,.91,.72],[1,.2,-.4])+ .81*impulse([.44,.5,-.32],[.78,.6,.85],[-.3,1,.6])-.92*impulse([.28,-.72,.45],[.8,.67,.95],[.42,.3,1.])
    else: raise ValueError(case)
    rk1=np.rint(fft.fftfreq(ref)*ref).astype(int); rk=np.array(np.meshgrid(rk1,rk1,rk1,indexing='ij')); VH=fft.fftn(V,axes=(-3,-2,-1),workers=2)/ref**3; UH=1j*np.cross(rk,VH,axis=0); WH=1j*np.cross(rk,UH,axis=0); WH*=np.max(abs(rk),axis=0)<=31; WR=fft.ifftn(WH,axes=(-3,-2,-1),workers=2).real*ref**3; scale=peak0/np.sqrt(np.sum(WR**2,axis=0)).max(); ix=n%ref; u=proj(1j*np.cross(k,VH[:,ix[:,None,None],ix[None,:,None],ix[None,None,:]],axis=0))*scale
    if case=='exact':
        u[:]=0
        pairs=[((1,0,0),(0,-2,1),(0,-1,-1)),((0,1,0),(-1,0,-2),(1,0,-1)),((0,0,1),(-2,1,0),(-1,-1,0)),((1,1,0),(-1,1,1),(2,-2,-1)),((1,0,1),(1,1,-1),(-2,-1,2)),((0,1,1),(0,-1,1),(1,2,-2)),((1,-1,1),(-3,-2,1),(-1,1,2))]
        for mode,a,b in pairs:
            h=-np.asarray(a)-1j*np.asarray(b);u[(slice(None),)+tuple(v%N for v in mode)]=h;u[(slice(None),)+tuple(-v%N for v in mode)]=h.conj()
    def rhs(u):
        v=I(u); w=I(1j*np.cross(k,u,axis=0)); return proj(F(np.cross(v,w,axis=0)))-nu*k2*u
    PN=fft.next_fast_len(pad*K+1); pn=np.rint(fft.fftfreq(PN)*PN).astype(int); pk=np.array(np.meshgrid(pn,pn,pn,indexing='ij')); pk2=np.sum(pk*pk,axis=0); pinv=np.zeros_like(pk2,dtype=float);pinv[pk2>0]=1/pk2[pk2>0]
    ox=np.where(abs(n)<=K)[0]; px=n[ox]%PN
    def up(a):
        r=np.zeros(a.shape[:-3]+(PN,PN,PN),complex);r[...,px[:,None,None],px[None,:,None],px[None,None,:]]=a[...,ox[:,None,None],ox[None,:,None],ox[None,None,:]];return r
    def pI(a):return fft.ifftn(a,axes=(-3,-2,-1),workers=2).real*PN**3
    def pF(a):return fft.fftn(a,axes=(-3,-2,-1),workers=2)/PN**3
    mat=lambda a:np.moveaxis(a,(0,1),(-2,-1));vec=lambda a:np.moveaxis(a,0,-1)
    grad=lambda a:mat(np.array([[pI(1j*pk[j]*a[i])for j in range(3)]for i in range(3)]))
    sym=lambda a:(a+a.swapaxes(-1,-2))*.5
    curl=lambda a:np.stack([a[...,2,1]-a[...,1,2],a[...,0,2]-a[...,2,0],a[...,1,0]-a[...,0,1]],axis=-1)
    dot=lambda a,b:np.sum(a*b,axis=-1);fdot=lambda a,b:np.sum(a*b,axis=(-2,-1));norm=lambda a:np.sqrt(fdot(a,a));mv=lambda a,b:np.einsum('...ij,...j->...i',a,b)
    trprod=lambda a,b:np.einsum('...ij,...ji->...',a,b)
    outer=lambda a,b:a[..., :,None]*b[...,None,:];so=lambda a,b:sym(outer(a,b));scalar=lambda a:a[...,None,None]
    avg=lambda a:np.mean(a,axis=(0,1,2));Vtor=(2*np.pi)**3
    # The simulation is unchanged; lambda is a diagnostic scale only.
    wh=1j*np.cross(k,u,axis=0);Z0=float(np.sum(abs(wh)**2)/2);E0=float(np.sum(abs(u)**2)/2);record=0;lam=lam0;jumps=[];stagehistory=[]
    def entropy_data(A,lam):
        r2=fdot(A,A);r=np.sqrt(r2);d=r2+lam*lam;x=r/lam
        # Stable series at zero (ordinary formula is fine for test lambdas, but avoid cancellation).
        psi=x*np.arctan(x)-.5*np.log1p(x*x)
        tang=np.divide(np.arctan(x),lam*r,out=np.full_like(r,1/lam**2),where=r>0)
        er=scalar(tang)*A
        return r2,r,d,psi,tang,er
    def fields(A,lam):
        S=sym(A);w=curl(A);m=dot(w,w);Sw=mv(S,w);P=dot(w,Sw);q=trprod(A,A);M=so(w,Sw);W=outer(w,w)
        pol=scalar(P)*M+(2/9)*scalar(q*q)*W;r2,r,d,psi,tang,er=entropy_data(A,lam)
        Phi=pol/scalar(d**3)
        return S,w,m,Sw,P,q,M,W,pol,r2,r,d,psi,tang,er,Phi
    def derivatives(A,D,B,second=False):
        S,w,m,Sw,P,q,M,W,pol,r2,r,d,psi,tang,er,Phi=D
        sb=sym(B);wb=curl(B);swb=mv(sb,w)+mv(S,wb);Pb=2*dot(wb,Sw)+dot(w,mv(sb,w));qb=2*trprod(A,B);Mb=so(wb,Sw)+so(w,swb);Wb=2*so(w,wb)
        polb=scalar(Pb)*M+scalar(P)*Mb+(2/9)*(scalar(2*q*qb)*W+scalar(q*q)*Wb)
        db=2*fdot(A,B);hp=-3*db/d**4
        dPhi=polb/scalar(d**3)+scalar(hp)*pol;dpsi=fdot(er,B)
        if not second:return dPhi,dpsi
        Pbb=2*dot(wb,mv(S,wb))+4*dot(wb,mv(sb,w));qbb=2*trprod(B,B);Mbb=2*so(wb,swb)+2*so(w,mv(sb,wb));Wbb=2*outer(wb,wb)
        polbb=scalar(Pbb)*M+2*scalar(Pb)*Mb+scalar(P)*Mbb+(2/9)*(scalar(2*qb*qb+2*q*qbb)*W+scalar(4*q*qb)*Wb+scalar(q*q)*Wbb)
        dbb=2*fdot(B,B);hpp=12*db*db/d**5-3*dbb/d**4
        DD=polbb/scalar(d**3)+2*scalar(hp)*polb+scalar(hpp)*pol
        radial=np.divide(fdot(A,B)**2,r2,out=np.zeros_like(r2),where=r2>0);radial=np.minimum(radial,fdot(B,B));Dpsi=radial/d+tang*(fdot(B,B)-radial)
        return dPhi,dpsi,DD,Dpsi
    def diag(u,t,lam,record):
        U=up(u);Ut=up(rhs(u));A=grad(U);At=grad(Ut);v=vec(pI(U));D=fields(A,lam);r2,r,s2,psi,tang,er=D[9:15];q=D[5]
        # full Poisson pressure q=tr(A^2), not restricted pressure.
        ph=pF(q)*pinv;H=mat(np.array([[pI(-pk[i]*pk[j]*ph)for j in range(3)]for i in range(3)]));VA=nu*grad(-pk2*U)
        erhat=Ut+pF(np.moveaxis(mv(A,v),-1,0))+1j*pk*ph+nu*pk2*U;EA=grad(erhat)
        Bs={'geometry':-A@A,'pressure':-H,'projection':EA};rates={};absrates={};erates={};total=np.zeros_like(A)
        for name,B in Bs.items():
            X,Y=derivatives(A,D,B);rates[name]=avg(X).tolist();absrates[name]=float(avg(norm(X)));erates[name]=float(avg(Y));total+=X
        dtPhi,dtpsi=derivatives(A,D,At);lapPhi,lapPsi=derivatives(A,D,VA)
        # exact chain-rule diffusion terms evaluated in each physical derivative direction.
        DDsum=np.zeros_like(A);Dps=0.;abs_by_axis=[];entropy_by_axis=[];max_ratio=0.;lower_defect=0.
        for axis in range(3):
            B=grad(1j*pk[axis]*U);_,_,DD,EP=derivatives(A,D,B,True);DDsum+=DD;Dps+=EP;abs_by_axis.append(float(nu*avg(norm(DD))));entropy_by_axis.append(float(nu*avg(EP)))
            normb=fdot(B,B);lb=normb/s2;lower_defect=max(lower_defect,float(np.max(np.maximum(lb-EP,0))));ratio=np.divide(norm(DD),EP,out=np.zeros_like(EP),where=EP>1e-30);max_ratio=max(max_ratio,float(np.max(ratio)));del B,DD,EP
        rates['viscosity']=avg(-nu*DDsum).tolist();absrates['viscosity']=float(nu*avg(norm(DDsum)));erates['viscosity']=float(-nu*avg(Dps));total-=nu*DDsum
        z=float(np.sum(abs(1j*np.cross(k,u,axis=0))**2)/2);en=float(np.sum(abs(u)**2)/2)
        # For periodic quadrature integrate transport and Laplacian: non-polynomial diagnostics need spatial refinement.
        out=dict(t=t,lambda_scale=lam,record=record,E=en,Z=z,meanPhi=avg(D[-1]).tolist(),meanPhi_norm=float(avg(norm(D[-1]))),meanentropy=float(avg(psi)),mean_dtPhi=avg(dtPhi).tolist(),mean_dtentropy=float(avg(dtpsi)),reaction_rates=rates,reaction_abs=absrates,reaction_total_abs=float(avg(norm(total))),entropy_rates=erates,axis_visc_abs=abs_by_axis,axis_entropy_diss=entropy_by_axis,mean_rhs=avg(total).tolist(),mean_entropy_rhs=float(sum(erates.values())),diffusion_chain_matrix=(avg(lapPhi)+nu*avg(DDsum)).tolist(),diffusion_entropy_chain=float(avg(lapPsi)+nu*avg(Dps)),entropy_hessian_lower_defect=lower_defect,max_hessian_ratio=max_ratio,pressure_H_L1=float(avg(norm(H))),A_L2sq=float(avg(r2)),trace_poisson_max=float(np.max(abs(np.trace(H,axis1=-2,axis2=-1)+q))),rmax=float(r.max()))
        out['tensor_spatial_closure']=(avg(dtPhi)-avg(total)).tolist();out['entropy_spatial_closure']=float(avg(dtpsi)-sum(erates.values()))
        Kcut=2.5*(z/Z0)**.4;low=(pk2<=Kcut**2);Al=grad(U*low);Ah=A-Al;Hl=mat(np.array([[pI(-pk[i]*pk[j]*ph*low)for j in range(3)]for i in range(3)]));VL=nu*grad(-pk2*U*low)
        LG,_=derivatives(A,D,-(Al@A+Ah@Al));LP,_=derivatives(A,D,-Hl);LV,_=derivatives(A,D,VL)
        out['low_K']=float(Kcut);out['low_geometry_sup']=float(np.max(norm(LG)));out['low_pressure_sup']=float(np.max(norm(LP)));out['low_viscosity_sup']=float(np.max(norm(LV)));out['low_actual_combined_sup']=float(np.max(norm(LG+LP+LV)));oA=float(np.max(norm(Al)));oH=float(np.max(norm(Hl)));oV=float(np.max(norm(VL)));out['low_bound_using_exact_derivative']={'geometry':(160/3)*(2*oA+oA*oA/lam),'pressure':(160/3)*oH/lam,'viscosity':(160/3)*oV/lam};return out
    steps=round(T/dt);stride=round(sample/dt);rows=[]
    # Optional diagnostic scale jump at T/2 even if no record, no modification of u.
    # Record-triggered jumps use increasing running hits; both kinds are labelled.
    did_demo=False
    def dojump(t,u,old,new,kind):
        A=grad(up(u));D0=fields(A,old);D1=fields(A,new);pd=D0[-1]-D1[-1];ed=D0[12]-D1[12];jumps.append(dict(t=t,kind=kind,old=old,new=new,meanPhi_jump=avg(-pd).tolist(),Phi_jump_norm=float(avg(norm(pd))),entropy_drop=float(avg(ed)),max_ratio=float(np.max(np.divide(norm(pd),ed,out=np.zeros_like(ed),where=ed>1e-30))),entropy_drop_negative=float(np.maximum(-ed,0).max())))
    for i in range(steps+1):
      t=i*dt;z=float(np.sum(abs(1j*np.cross(k,u,axis=0))**2)/2)
      while z>=2**(record+1)*Z0:
        rows.append(diag(u,t,lam,record));record+=1;new=lam*4;dojump(t,u,lam,new,'actual_enstrophy_record');lam=new;rows.append(diag(u,t,lam,record))
      if case!='exact' and i==steps//2 and record==0 and not did_demo and i>0:
        # This is solely a diagnostic nondecreasing normalization, not a physical record.
        rows.append(diag(u,t,lam,record));dojump(t,u,lam,lam*2,'diagnostic_scale_jump');lam*=2;did_demo=True;rows.append(diag(u,t,lam,record))
      if i%stride==0 or i==steps:
        r=diag(u,t,lam,record);rows.append(r);print(N,PN,t,z,lam,r['entropy_spatial_closure'],np.max(abs(np.array(r['tensor_spatial_closure']))),flush=True)
      if i==steps:break
      a=rhs(u);b=rhs(u+dt*a/2);c=rhs(u+dt*b/2);e=rhs(u+dt*c);u+=dt*(a+2*b+2*c+e)/6
    return dict(N=N,PN=PN,dt=dt,T=T,nu=nu,lambda0=lam0,initialZ=Z0,initialE=E0,case=case,record_count=record,rows=rows,jumps=jumps)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--N',type=int);p.add_argument('--dt',type=float);p.add_argument('--T',type=float,default=.12);p.add_argument('--sample',type=float,default=.02);p.add_argument('--case',default='irregular');p.add_argument('--peak0',type=float,default=5.);p.add_argument('--nu',type=float,default=.02);p.add_argument('--lam0',type=float,default=2.);p.add_argument('--pad',type=int,default=6);p.add_argument('--out');a=p.parse_args();json.dump(run(a.N,a.dt,a.T,a.case,a.nu,a.sample,a.peak0,a.lam0,a.pad),open(a.out,'w'),indent=2)
