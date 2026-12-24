import numpy as np, scipy.fft as fft, json, sys, hashlib, os, csv, io, time
from fractions import Fraction
from scipy.integrate import cumulative_trapezoid
KS=np.array([[1,0,0],[0,1,0],[1,1,0],[0,0,1],[1,0,1],[1,1,1]])
X=np.array([0,-1000,-3000,-1000,1000,-2000,-1000,-2000,2000,-2000,-4000,-4000,-2000,-1000,-3000,2000,1000,-2000,-1000,-4000,3000,1000,1000,3000]).reshape(-1,4)
NU=float(Fraction("83/260700"))
def grids(n):
    k=np.fft.fftfreq(n,1/n).round().astype(int)
    z=np.arange(n//2+1)
    K=np.array(np.broadcast_arrays(k[:,None,None],k[None,:,None],z[None,None,:]))
    A=(K*K).sum(axis=0)
    W=np.ones_like(A);W[:,:,1:-1]=2
    return K,A,W
def cross(a,b):
    return np.array([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
def project(v,k,a):
    return v-k*((v*k).sum(axis=0)/np.maximum(a,1))
LAST_UMAX=0.
def prod(u,k,monitor=False):
    global LAST_UMAX
    n=u.shape[1];real=fft.irfftn(np.concatenate((u,1j*cross(k,u))),s=(n,n,n),axes=(1,2,3),norm='forward',workers=2)
    if monitor:LAST_UMAX=float(np.sqrt((real[:3]*real[:3]).sum(axis=0)).max())
    return fft.rfftn(cross(real[:3],real[3:]),axes=(1,2,3),norm='forward',workers=2)
def inner(u,v,W):
    return float(np.sum((u.conj()*v).real*W))
def initial(n):
    u=np.zeros((3,n,n,n//2+1),complex)
    for k,x in zip(KS,X):
        p=np.cross(k,[1,0,0])
        if not np.any(p):p=np.cross(k,[0,1,0])
        q=np.cross(k,p)
        v=((x[0]+1j*x[2])*p+(x[1]+1j*x[3])*q)/1000
        u[:,k[0]%n,k[1]%n,k[2]]=v
        if k[2]==0:u[:,-k[0]%n,-k[1]%n,0]=v.conj()
    return u
def run(n,dt,end,tag,checkpoint=None):
    k,a,W=grids(n);cut=(n-1)//3
    mask=(np.abs(k)<=cut).all(axis=0)
    def rhs(u):
        b=project(prod(u,k,monitor=True),k,a)*mask
        return b-NU*a*u
    # n_pad>4*cut, so all nonlinear frequencies from retained field are represented exactly.
    npad=4*cut+2;kp,ap,Wp=grids(npad)
    inds=np.r_[np.arange(cut+1),np.arange(-cut,0)]
    iz=np.arange(cut+1)
    def diag(t,u,eloss,j):
        up=np.zeros((3,npad,npad,npad//2+1),complex)
        up[np.ix_(np.arange(3),inds%npad,inds%npad,iz)]=u[np.ix_(np.arange(3),inds%n,inds%n,iz)]
        lam=prod(up,kp)
        bp=project(lam,kp,ap);bp[:,0,0,0]=0
        U=inner(up,up,Wp);Z=inner(up,ap*up,Wp);A=inner(ap*up,ap*up,Wp)
        B=inner(bp,bp,Wp);P=inner(ap*up,bp,Wp);D=NU*A;H=P-D;m=Z/U
        c=(ap-m)*up;L=inner(bp-2*NU*c,bp-2*NU*c,Wp)/(4*NU);delta=4*NU*L/B
        tail=np.abs(kp).max(axis=0)>=int(np.ceil(.8*cut));b_out=np.abs(kp).max(axis=0)>cut
        row=dict(t=t,E=U/2,Z=Z,A=A,B=B,P=P,D=D,H=H,m=m,r=A/(U*m*m)-1,L=L,delta=delta,J=j,E_loss=eloss,div=inner((kp*up).sum(axis=0),(kp*up).sum(axis=0),Wp)/Z,energy_defect=inner(up,bp,Wp),square_defect=H-(B/(4*NU)-NU*Z*Z/U-L),tail_E=inner(up,up*tail,Wp)/U,tail_Z=inner(up,ap*up*tail,Wp)/Z,tail_D=inner(ap*up,ap*up*tail,Wp)/A,B_out=inner(bp,bp*b_out,Wp)/B)
        # Full pressure, strain and viscous production derivatives on exact
        # padded quadrature for this retained field. p*=p+|u|²/2.
        inv=lambda v:fft.irfftn(v,s=(npad,)*3,axes=(-3,-2,-1),norm='forward',workers=2)
        ur=inv(up); omhat=1j*cross(kp,up);om=inv(omhat)
        grad=1j*kp[None,:]*up[:,None]
        Sh=(grad+grad.swapaxes(0,1))/2
        S=inv(Sh);S_om=np.sum(S*om[None,:],axis=1)
        pstar=-1j*(kp*lam).sum(axis=0)/np.maximum(ap,1)
        p=pstar-fft.rfftn(.5*(ur*ur).sum(axis=0),axes=(-3,-2,-1),norm='forward',workers=2)
        Hess=inv(-kp[:,None]*kp[None,:]*p)
        pp_strain=float(np.mean((S_om*S_om).sum(axis=0)))
        pp_pressure=float(-np.mean((om[:,None]*Hess*om[None,:]).sum(axis=(0,1))))
        pp_visc=float(NU*np.mean(2*(inv(-ap*omhat)*S_om).sum(axis=0)+(om[:,None]*inv(-ap*Sh)*om[None,:]).sum(axis=(0,1))))
        w=bp-NU*ap*up
        Dp=2*NU*inner(ap*up,ap*w,Wp)
        # independent H' pairing with full velocity tangent, unprojected
        # rotational derivative pairs equally with divergence-free -Δu.
        wr=inv(w);curw=inv(1j*cross(kp,w));ar=inv(ap*up)
        hp_direct=inner(w,ap*w,Wp)+float(np.mean((ar*(cross(wr,om)+cross(ur,curw))).sum(axis=0)))-NU*inner(ap*up,ap*w,Wp)
        Hp=pp_strain+pp_pressure+pp_visc-Dp
        Q=2*(U/2)*H/(NU*Z*Z)
        Qp=2*(U/2)*Hp/(NU*Z*Z)-NU*Z/(U/2)*Q*(2*Q+1)
        row.update(Hprime=Hp,Hprime_direct=hp_direct,Hprime_residual=Hp-hp_direct,Pprime_strain=pp_strain,Pprime_pressure=pp_pressure,Pprime_visc=pp_visc,Dprime=Dp,Q=Q,Qprime=Qp,phi=max(H,0)/(2*Z*Z),joint=max(H,0)/(2*Z*Z)+2*j,umax=float(np.sqrt((ur*ur).sum(axis=0)).max()))
        return row
    if checkpoint:
        old=np.load(checkpoint);oldn=int(old['n']);oldcut=int(old['cut']);oldinds=np.r_[np.arange(oldcut+1),np.arange(-oldcut,0)];oldiz=np.arange(oldcut+1)
        assert cut>=oldcut and abs(float(old['nu'])-NU)<1e-14
        u=np.zeros((3,n,n,n//2+1),complex)
        u[np.ix_(np.arange(3),oldinds%n,oldinds%n,oldiz)]=old['u'][np.ix_(np.arange(3),oldinds%oldn,oldinds%oldn,oldiz)]
        t0=float(old['t']);j=float(old['J']);eloss=float(old['E_loss']);E0=float(old['E0'])
    else:
        u=initial(n);t0=0.;j=eloss=0.;E0=inner(u,u,W)/2
    steps=round((end-t0)/dt);rows=[]
    outdir=os.path.dirname(os.path.abspath(tag))
    os.makedirs(outdir,exist_ok=True)
    file=open(tag+'.csv','w',newline='');writer=None
    start=time.monotonic();tailmask=np.abs(k).max(axis=0)>=int(np.ceil(.8*cut))
    # RK4 with stage quadrature of energy/J; exact retained P and D via RHS at each stage.
    def stage(u):
        w=rhs(u)
        Z=inner(u,a*u,W);H=inner(a*u,w,W)
        return w,NU*Z,max(H,0)**2/Z**3
    for i in range(steps+1):
        cheap_tail=inner(a*u,a*u*tailmask,W)/max(inner(a*u,a*u,W),1e-300)
        if i in (0,1,2) or i%(max(1,round(.01/dt)))==0 or i==steps or cheap_tail>1e-4:
            t=t0+i*dt
            row=diag(t,u,eloss,j)
            row['energy_balance_relative']=(row['E']+row['E_loss']-E0)/E0
            row['gate_pass']=bool(row['tail_D']<=1e-4 and row['B_out']<=1e-4 and abs(row['energy_balance_relative'])<=1e-5 and abs(row['Hprime_residual'])<=1e-7*max(1.,abs(row['Hprime']),abs(row['Hprime_direct'])) and dt*row['umax']*np.sqrt(3)*cut<1.6 and dt*NU*3*cut*cut<.7 and np.isfinite(row['H']))
            row['gate_reason']='PASS' if row['gate_pass'] else 'FULL_DIAGNOSTIC_GATE'
            rows.append(row)
            if writer is None:writer=csv.DictWriter(file,fieldnames=row.keys());writer.writeheader()
            writer.writerow(row);file.flush()
            if not row['gate_pass']:
                end=t;print("GATE",json.dumps(row),flush=True);break
            # Atomic replace of most recent accepted checkpoint in this private campaign directory.
            np.savez(tag+'_tmp.npz',u=u,n=n,cut=cut,t=t,nu=NU,J=j,E_loss=eloss,E0=E0)
            os.replace(tag+'_tmp.npz',tag+'_accepted.npz')
            if i%(max(1,round(.02/dt)))==0 or i==steps:print("PROGRESS",json.dumps({k:row[k] for k in ('t','H','Q','Qprime','tail_D','B_out','energy_balance_relative','Hprime_residual')}),flush=True)
        if i==steps:break
        q1,e1,j1=stage(u)
        if dt*LAST_UMAX*np.sqrt(3)*cut>=1.6 or dt*NU*3*cut*cut>=.7:
            t=t0+i*dt;row=diag(t,u,eloss,j);row['energy_balance_relative']=(row['E']+row['E_loss']-E0)/E0;row['gate_pass']=False;row['gate_reason']='PER_STEP_CFL';rows.append(row);writer.writerow(row);file.flush();print('GATE',json.dumps(row),flush=True);end=t;break
        q2,e2,j2=stage(u+.5*dt*q1);q3,e3,j3=stage(u+.5*dt*q2);q4,e4,j4=stage(u+dt*q3)
        u+=(dt/6)*(q1+2*q2+2*q3+q4);eloss+=(dt/6)*(e1+2*e2+2*e3+e4);j+=(dt/6)*(j1+2*j2+2*j3+j4)
    file.close()
    return dict(n=n,cut=cut,dt=dt,t_end=end,nu=NU,rows=rows,elapsed=time.monotonic()-start)
if __name__=="__main__":
    NU=float(Fraction(sys.argv[4]));print("RESULT",json.dumps(run(int(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]),sys.argv[5],sys.argv[6] if len(sys.argv)>6 else None)),flush=True)
