import numpy as np, scipy.fft as fft, json, sys, hashlib, os, csv, io, time
from fractions import Fraction
from scipy.integrate import cumulative_trapezoid
KS=np.array([[1,0,0],[0,1,0],[1,1,0],[0,0,1],[1,0,1],[1,1,1]])
X=np.array([0,-1000,-3000,-1000,1000,-2000,-1000,-2000,2000,-2000,-4000,-4000,-2000,-1000,-3000,2000,1000,-2000,-1000,-4000,3000,1000,1000,3000]).reshape(-1,4)
NU=float(Fraction("83/260700"))
def grids(n):
    k=np.fft.fftfreq(n,1/n).round().astype(int)
    z=np.arange(n//2+1)
    K=np.array(np.broadcast_arrays(k[:,None,None],k[None,:,None],z[None,None,:]),dtype=np.int16)
    # Compact integer symbols; A float64 prevents overflow in A*A on large padded grids.
    A=np.square(K[0],dtype=np.float64)
    A+=np.square(K[1],dtype=np.float64);A+=np.square(K[2],dtype=np.float64)
    W=np.ones(A.shape,dtype=np.int8);W[:,:,1:-1]=2
    return K,A,W
def cross(a,b):
    out=np.empty_like(a,dtype=np.result_type(a,b))
    for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]:out[i]=a[j]*b[k]-a[k]*b[j]
    return out
def kcross(k,v):
    out=np.empty_like(v)
    for i,j,l in [(0,1,2),(1,2,0),(2,0,1)]:out[i]=k[j]*v[l]-k[l]*v[j]
    return out
def kdot(v,k):
    d=v[0]*k[0]
    for i in (1,2):d+=v[i]*k[i]
    return d
def project(v,k,a):
    d=kdot(v,k)/np.maximum(a,1)
    for i in range(3):v[i]-=k[i]*d
    return v
LAST_UMAX=0.
def prod(u,k,monitor=False,return_real=False):
    global LAST_UMAX
    n=u.shape[1];omhat=1j*kcross(k,u)
    inv=lambda v:fft.irfftn(v,s=(n,n,n),axes=(-3,-2,-1),norm='forward',workers=2)
    ur=inv(u);om=inv(omhat)
    if monitor:
        vel=ur[0]*ur[0]
        for i in (1,2):vel+=ur[i]*ur[i]
        LAST_UMAX=float(np.sqrt(vel.max()));del vel
    lam=fft.rfftn(cross(ur,om),axes=(-3,-2,-1),norm='forward',workers=2)
    return (lam,ur,om,omhat) if return_real else lam
def inner(u,v,W):
    if u.ndim==W.ndim:return float(np.sum((u.conj()*v).real*W))
    return sum(float(np.sum((u[i].conj()*v[i]).real*W)) for i in range(3))
def power(u):
    r=np.abs(u[0])**2
    for i in (1,2):r+=np.abs(u[i])**2
    return r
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
    npad=fft.next_fast_len(4*cut+2,real=True);npad=2*((npad+1)//2);kp,ap,Wp=grids(npad)
    inds=np.r_[np.arange(cut+1),np.arange(-cut,0)]
    iz=np.arange(cut+1)
    def diag(t,u,eloss,j):
        up=np.zeros((3,npad,npad,npad//2+1),complex)
        up[np.ix_(np.arange(3),inds%npad,inds%npad,iz)]=u[np.ix_(np.arange(3),inds%n,inds%n,iz)]
        lam,ur,om,omhat=prod(up,kp,return_real=True)
        pstar=-1j*kdot(lam,kp)/np.maximum(ap,1)
        bp=project(lam,kp,ap);bp[:,0,0,0]=0
        # Power moments use one scalar accumulator, avoiding 3x temporary arrays.
        pu=power(up);pb=power(bp)
        U=float(np.sum(pu*Wp));Z=float(np.sum(pu*Wp*ap));A=float(np.sum(pu*Wp*ap*ap))
        B=float(np.sum(pb*Wp));P=inner(up,bp,Wp*ap);D=NU*A;H=P-D;m=Z/U
        L=0.
        for i in range(3):
            c=bp[i]-2*NU*(ap-m)*up[i]
            L+=inner(c,c,Wp)/(4*NU)
        del c
        delta=4*NU*L/B
        maxk=np.maximum(np.maximum(np.abs(kp[0]),np.abs(kp[1])),np.abs(kp[2]))
        tail=maxk>=int(np.ceil(.8*cut));b_out=maxk>cut;del maxk
        div=kdot(up,kp)
        row=dict(t=t,E=U/2,Z=Z,A=A,B=B,P=P,D=D,H=H,m=m,r=A/(U*m*m)-1,L=L,delta=delta,J=j,E_loss=eloss,div=inner(div,div,Wp)/Z,energy_defect=inner(up,bp,Wp),square_defect=H-(B/(4*NU)-NU*Z*Z/U-L),tail_E=float(np.sum(pu*Wp*tail))/U,tail_Z=float(np.sum(pu*Wp*ap*tail))/Z,tail_D=float(np.sum(pu*Wp*ap*ap*tail))/A,B_out=float(np.sum(pb*Wp*b_out))/B)
        del pu,pb,div,tail,b_out
        inv=lambda v:fft.irfftn(v,s=(npad,)*3,axes=(-3,-2,-1),norm='forward',workers=2)
        vel=ur[0]*ur[0]
        for i in (1,2):vel+=ur[i]*ur[i]
        umax=float(np.sqrt(vel.max()))
        pstar-=fft.rfftn(.5*vel,axes=(-3,-2,-1),norm='forward',workers=2)
        p=pstar;del vel
        # Sequential scalar FFTs: never allocate 9-component gradient/Hessian tensors.
        pp_strain=pp_pressure=pp_visc=0.
        for i in range(3):
            som=np.zeros_like(om[i])
            for j2 in range(3):
                sh=.5j*(kp[j2]*up[i]+kp[i]*up[j2])
                sr=inv(sh);som+=sr*om[j2];del sr
                sh*=(-ap);deltas=inv(sh);del sh
                pp_visc+=NU*float(np.mean(om[i]*deltas*om[j2]));del deltas
                hij=inv(-kp[i]*kp[j2]*p)
                pp_pressure-=float(np.mean(om[i]*hij*om[j2]));del hij
            pp_strain+=float(np.mean(som*som))
            dom=inv(-ap*omhat[i])
            pp_visc+=2*NU*float(np.mean(dom*som));del dom,som
        del p,pstar,omhat
        for i in range(3):bp[i]-=NU*ap*up[i]
        w=bp
        Dp=2*NU*inner(up,w,Wp*ap*ap)
        hp_direct=inner(w,w,Wp*ap)-NU*inner(up,w,Wp*ap*ap)
        wr=inv(w);curw=inv(1j*kcross(kp,w))
        for i,j2,l in [(0,1,2),(1,2,0),(2,0,1)]:
            ar=inv(ap*up[i])
            hp_direct+=float(np.mean(ar*(wr[j2]*om[l]-wr[l]*om[j2]+ur[j2]*curw[l]-ur[l]*curw[j2])))
            del ar
        del wr,curw,up,w,bp,lam,ur,om
        Hp=pp_strain+pp_pressure+pp_visc-Dp
        Q=2*(U/2)*H/(NU*Z*Z)
        Qp=2*(U/2)*Hp/(NU*Z*Z)-NU*Z/(U/2)*Q*(2*Q+1)
        row.update(Hprime=Hp,Hprime_direct=hp_direct,Hprime_residual=Hp-hp_direct,Pprime_strain=pp_strain,Pprime_pressure=pp_pressure,Pprime_visc=pp_visc,Dprime=Dp,Q=Q,Qprime=Qp,phi=max(H,0)/(2*Z*Z),joint=max(H,0)/(2*Z*Z)+2*j,umax=umax)
        return row
    assert n==256 and checkpoint, "N256 continuation only: no initial-field reconstruction"
    with np.load(checkpoint,allow_pickle=False) as old:
        oldn=int(old['n']);oldcut=int(old['cut']);oldinds=np.r_[np.arange(oldcut+1),np.arange(-oldcut,0)];oldiz=np.arange(oldcut+1)
        assert oldn in (192,256) and cut>=oldcut and abs(float(old['nu'])-NU)<1e-14
        assert min(abs(float(old['t'])-x) for x in (.10,.12))<1e-12, "only exact source or preceding bounded segment"
        u=np.zeros((3,n,n,n//2+1),complex)
        src=old['u']
        # All complex coefficients supported by the old contiguous signed modes are copied exactly.
        oldix=np.ix_(np.arange(3),oldinds%oldn,oldinds%oldn,oldiz)
        newix=np.ix_(np.arange(3),oldinds%n,oldinds%n,oldiz)
        u[newix]=src[oldix]
        assert np.array_equal(u[newix],src[oldix])
        del src
        t0=round(float(old['t']),12);j=float(old['J']);eloss=float(old['E_loss']);E0=float(old['E0'])
    assert E0==221.0 and abs(NU-float(Fraction("67/116700")))<1e-15
    assert (t0,end) in ((.10,.12),(.12,.15)), "restricted chronological segment schedule"
    assert dt in (.000125,.0000625), 'matched N256 timestep pair only'
    steps=round((end-t0)/dt);assert abs(t0+steps*dt-end)<1e-12;rows=[]
    outdir=os.path.dirname(os.path.abspath(tag))
    os.makedirs(outdir,exist_ok=True)
    file=open(tag+'.csv','w',newline='');writer=None
    start=time.monotonic();tailmask=np.abs(k).max(axis=0)>=int(np.ceil(.8*cut))
    cadence=max(1,round(.0025/dt)) # stricter than N192 .01 full-output gate cadence
    assert abs(cadence*dt-.0025)<1e-12
    # RK4 with stage quadrature of energy/J; exact retained P and D via RHS at each stage.
    class StageGate(Exception): pass
    def tail_fraction(v):
        pv=power(v); moment=pv*W*a*a
        return float(np.sum(moment,where=tailmask))/max(float(np.sum(moment)),1e-300)
    def stage(u,i):
        tail=tail_fraction(u)
        if not np.isfinite(tail) or tail>1e-4:raise StageGate(dict(stage=i,reason='D_TAIL',tail_D=tail))
        w=rhs(u)
        cfl=dt*LAST_UMAX*np.sqrt(3)*cut; visc_cfl=dt*NU*3*cut*cut
        if not np.isfinite(cfl) or cfl>=1.6 or visc_cfl>=.7:raise StageGate(dict(stage=i,reason='CFL',CFL=cfl,visc_CFL=visc_cfl))
        Z=inner(u,a*u,W);H=inner(a*u,w,W)
        if not np.isfinite(Z) or Z<=0 or not np.isfinite(H):raise StageGate(dict(stage=i,reason='NONFINITE_OR_ZERO_ENSTROPHY'))
        return w,NU*Z,max(H,0)**2/Z**3
    for i in range(steps+1):
        cheap_tail=tail_fraction(u)
        if i==0 or i%cadence==0 or i==steps or not np.isfinite(cheap_tail) or cheap_tail>1e-4:
            t=t0+i*dt
            row=diag(t,u,eloss,j)
            row['energy_balance_relative']=(row['E']+row['E_loss']-E0)/E0
            row['EZ']=row['E']*row['Z'];row['K_excess']=row['H']-NU*row['Z']**2/(2*row['E']);row['k']=row['K_excess']/row['Z']**2;row['E0_over_E']=E0/row['E']
            row['gate_pass']=bool(row['tail_D']<=1e-4 and row['B_out']<=1e-4 and abs(row['energy_balance_relative'])<=1e-5 and abs(row['Hprime_residual'])<=1e-7*max(1.,abs(row['Hprime']),abs(row['Hprime_direct'])) and dt*row['umax']*np.sqrt(3)*cut<1.6 and dt*NU*3*cut*cut<.7 and np.isfinite(row['H']) and np.isfinite(row['tail_D']) and np.isfinite(row['B_out']) and row['div']<=1e-20 and abs(row['energy_defect'])<=1e-7*max(1.,row['B']) and abs(row['square_defect'])<=1e-7*max(1.,abs(row['H']),row['B']/(4*NU),row['L']))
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
        q1=q2=q3=q4=None
        try:
            q1,e1,j1=stage(u,1)
            q2,e2,j2=stage(u+.5*dt*q1,2)
            q3,e3,j3=stage(u+.5*dt*q2,3)
            q4,e4,j4=stage(u+dt*q3,4)
        except StageGate as ex:
            # No failed stage is advanced or written as accepted. Retain the previous full-gate checkpoint.
            q1=q2=q3=q4=None
            detail=ex.args[0];detail.update(t_base=t0+i*dt,dt=dt)
            with open(tag+'_stage_gate.json','w') as gf:json.dump(detail,gf,indent=2)
            print('STAGE_GATE',json.dumps(detail),flush=True);end=t0+i*dt
            break
        u+=(dt/6)*(q1+2*q2+2*q3+q4);del q1,q2,q3,q4;eloss+=(dt/6)*(e1+2*e2+2*e3+e4);j+=(dt/6)*(j1+2*j2+2*j3+j4)
    file.close()
    return dict(n=n,cut=cut,dt=dt,t_end=end,nu=NU,rows=rows,elapsed=time.monotonic()-start)
if __name__=="__main__":
    assert len(sys.argv)==7, "explicit accepted checkpoint required"
    NU=float(Fraction(sys.argv[4]));print("RESULT",json.dumps(run(int(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]),sys.argv[5],sys.argv[6] if len(sys.argv)>6 else None)),flush=True)
