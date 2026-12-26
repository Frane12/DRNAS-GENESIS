"""Memory-bounded prospective axial replay. Full signed PDE pressure and Hprime on scalar half grids.
The half-grid >4K accounts for ALL modes of quadratic products; no truncation of diagnostic outputs.
Hprime = <w, AN + omega x Au + curl(Au x u) - 2 nu A^2 u>, w=N-nu Au.
No imposed turnover, no extra dissipation. Cubic pressure-tangent diagnostic unavailable.
"""
import argparse, tempfile, hashlib, json, math, sys, os, gc, time
from pathlib import Path
import numpy as np
from scipy import fft
import nemesis_axial_native_pressure_transition as base
from nemesis_axial_native_pressure_transition import NU,CAP,tf,sym,skew,dh,hval,realdot,Grid,portable_floats
orig_diag=base.diag
orig_rhs=Grid.rhs
orig_step=base.step

def native_rhs(self,u):
    # Scalar FFTs; no full complex inverse vector buffers.
    shape=(3,self.n,self.n,self.n)
    ur=np.empty(shape,np.float64);om=np.empty(shape,np.float64)
    for j in range(3):
        ur[j]=fft.ifftn(u[j],norm="forward",workers=self.workers).real
        k=(j+1)%3;l=(j+2)%3
        z=1j*(self.k[k]*u[l]-self.k[l]*u[k])
        om[j]=fft.ifftn(z,norm="forward",workers=self.workers).real
        del z
    out=np.empty_like(u)
    for j in range(3):
        k=(j+1)%3;l=(j+2)%3
        z=ur[k]*om[l];z-=ur[l]*om[k]
        out[j]=fft.fftn(z,norm="forward",workers=self.workers);del z
    del ur,om
    div=np.zeros_like(out[0])
    for j in range(3):div+=self.k[j]*out[j]
    div*=self.ki
    for j in range(3):
        out[j]-=self.k[j]*div
        out[j]-=NU*self.k2*u[j]
        out[j]*=self.mask
    return out

def native_at(self,u,phase,der=(),lap=0):
    w=phase
    for j in der:w=w*(1j*self.k[j])
    if lap:w=w*(-self.k2)**lap
    if u.ndim==3:return float(np.einsum("ijk,ijk->",u,w,optimize=False).real)
    return np.array([np.einsum("ijk,ijk->",u[j],w,optimize=False).real for j in range(3)])

def step(g,u,x,dt):
    # Algebraically identical four-stage RK4, live stage and accumulated slope only.
    if dt*g.cut*float(np.sum(np.sqrt(np.sum(abs(u)**2,axis=0))))>.22:return None,"CFL"
    zs=[g.energy(u)[1]];k=g.rhs(u);l=g.vel(u,x)
    acc=k.copy();accx=l.copy();tails=[]
    for factor,coef,label in [(0.5,2,"stage2"),(0.5,2,"stage3"),(1,1,"stage4")]:
        v=u+dt*factor*k;xp=x+dt*factor*l
        del k
        tail=g.tail(v)
        if tail>base.GATE or not np.isfinite(v).all():return None,label+" tail/nonfinite"
        tails.append(tail);zs.append(g.energy(v)[1]);k=g.rhs(v);l=g.vel(v,xp);del v
        acc+=coef*k;accx+=coef*l
    del k
    un=u+dt*acc/6;xn=x+dt*accx/6;del acc
    tail=g.tail(un)
    if tail>base.GATE or not np.isfinite(un).all():return None,"endpoint tail/nonfinite"
    loss=NU*dt*(zs[0]+2*zs[1]+2*zs[2]+zs[3])/6
    return (un,xn,loss,max(*tails,tail)),None

def quartic_half(g,u,x):
    # Half spectrum in z; n even so Nyquist is well outside all quadratic output.
    m=fft.next_fast_len(4*g.cut+2,real=True)
    while m%2 or m<=4*g.cut:m=fft.next_fast_len(m+1,real=True)
    f=np.rint(fft.fftfreq(m)*m).astype(np.int64)
    kz=np.arange(m//2+1,dtype=np.int64)
    K=(f[:,None,None],f[None,:,None],kz[None,None,:])
    shape=(m,m,m//2+1);rshape=(m,m,m)
    k2=K[0]**2+K[1]**2+K[2]**2
    ix=g.f%m;iz=np.arange(g.n//2)
    pick=np.ix_(ix,ix,iz)
    weights=np.ones((1,1,m//2+1));weights[...,1:-1]=2
    def pad(v):
        z=np.zeros(shape,np.complex128)
        z[pick]=v[:,:,:g.n//2]
        return z
    def inv(v):
        z=pad(v)
        return fft.irfftn(z,s=rshape,axes=(0,1,2),norm="forward",workers=g.workers)
    def fwd(v):return fft.rfftn(v,axes=(0,1,2),norm="forward",workers=g.workers)
    def crossfft(V,W,j):
        k=(j+1)%3;l=(j+2)%3
        z=V[k]*W[l];z-=V[l]*W[k]
        return fwd(z)
    def pmom(ph,pos):
        ps=[np.exp(1j*a*pos[j]) for j,a in enumerate((f,f,kz))]
        GP=np.zeros(3);Hess=np.zeros((3,3))
        for i in range(0,m,4):
            sl=slice(i,min(m,i+4))
            kk=(K[0][sl],K[1],K[2])
            z=ph[sl]*ps[0][sl,None,None]*ps[1][None,:,None]*ps[2][None,None,:]*weights
            for j in range(3):
                GP[j]-=np.sum(z.imag*kk[j],dtype=np.float64)
                for l in range(3):Hess[j,l]-=np.sum(z.real*kk[j]*kk[l],dtype=np.float64)
        return GP,Hess
    P=0.;Hprime=0.;E,Z,A2=g.energy(u)
    # About 5 GB of disposable mapped work at N256; all FFT calls scalar.
    with tempfile.TemporaryDirectory(prefix="ns-quartic-",dir=os.environ.get("RUNNER_TEMP")) as td:
        def mm(name,dtype,sh):
            return np.memmap(Path(td)/(name+".bin"),dtype=dtype,mode="w+",shape=(3,)+sh)
        U=mm("U",np.float64,rshape);O=mm("O",np.float64,rshape);A=mm("A",np.float64,rshape)
        for j in range(3):
            U[j]=inv(u[j]);A[j]=inv(g.k2*u[j]); k=(j+1)%3;l=(j+2)%3
            O[j]=inv(1j*(g.k[k]*u[l]-g.k[l]*u[k]))
        U.flush();O.flush();A.flush()
        F=mm("F",np.complex128,shape);B=mm("B",np.complex128,shape)
        div=np.zeros(shape,np.complex128)
        for j in range(3):
            F[j]=crossfft(U,O,j);B[j]=crossfft(A,U,j)
            div+=K[j]*F[j]
        F.flush();B.flush()
        for i in range(0,m,4):
            sl=slice(i,min(m,i+4));kk=k2[sl]
            np.divide(div[sl],kk,out=div[sl],where=kk!=0)
        div[0,0,0]=0
        kin=U[0]*U[0]
        for j in (1,2):kin+=U[j]*U[j]
        kin*=.5;ph=fwd(kin);del kin
        ph*=-1;ph-=1j*div;ph[0,0,0]=0
        pressure_mom=[pmom(ph,p) for p in x];del ph
        for j in range(3):
            Q=crossfft(O,A,j);padu=pad(u[j]);padu*=k2
            k=(j+1)%3;l=(j+2)%3
            for i in range(0,m,4):
                sl=slice(i,min(m,i+4));kk=(K[0][sl],K[1],K[2]);ks=k2[sl]
                N=F[j,sl]-kk[j]*div[sl]
                Au=padu[sl]
                w=N-NU*Au
                W=ks*N+Q[sl]+1j*(kk[k]*B[l,sl]-kk[l]*B[k,sl])-2*NU*ks*Au
                P+=np.sum((np.conj(Au)*N).real*weights,dtype=np.float64)
                Hprime+=np.sum((np.conj(w)*W).real*weights,dtype=np.float64)
            del Q,padu
        del U,O,A,F,B,div
    return E,Z,A2,float(P),float(Hprime),pressure_mom

def diag(g,u,x,t,loss,E0,dt,full_jet=True):
 full_jet=False  # no cubic pressure tangent, full Hprime retained
 E,Z,A2,P,Hprime,pm=quartic_half(g,u,x)
 H=P-NU*A2
 native=g.rhs(u)
 endpoints=[]
 for pos,(gp,K) in zip(x,pm):
  pg=g.phase(pos);U=g.at(u,pg)
  G=np.column_stack([g.at(u,pg,(j,)) for j in range(3)])
  dG=np.stack([np.column_stack([g.at(u,pg,(l,j)) for j in range(3)]) for l in range(3)])
  lapG=np.column_stack([g.at(u,pg,(j,),lap=1) for j in range(3)])
  lap=g.at(u,pg,lap=1)
  a=-gp+NU*lap;DG=-G@G-K+NU*lapG
  native_a=g.at(native,pg)+G@U
  native_DG=np.column_stack([g.at(native,pg,(j,)) for j in range(3)])+np.einsum('l,lij->ij',U,dG)
  if full_jet:
   ppbig=hp.phase(pos); DKt=np.array([[hp.at(pt,ppbig,(i,j)) for j in range(3)] for i in range(3)]); del ppbig
   DKa=np.array([[sum(U[l]*h.at(ph,pp,(l,i,j)) for l in range(3)) for j in range(3)] for i in range(3)])
   DK=DKt+DKa
   DlapG=np.column_stack([h.at(w,pp,(j,),lap=1) for j in range(3)])+sum(U[l]*np.column_stack([g.at(u,pg,(l,j),lap=1) for j in range(3)]) for l in range(3))
   D2G=-(DG@G+G@DG)-DK+NU*DlapG
  else:DKt=DKa=DK=DlapG=D2G=None
  endpoints.append(dict(u=U,G=G,dG=dG,lapG=lapG,gp=gp,lap=lap,K=K,a=a,DG=DG,native_a=native_a,native_DG=native_DG,DK=DK,DKt=DKt,DKa=DKa,DlapG=DlapG,D2G=D2G))
 U,V=endpoints
 T=U['G']-V['G'];DT=U['DG']-V['DG'];dK=U['K']-V['K'];Y=tf(dK);X=sym(T);O=skew(T)
 Gbar=(U['G']+V['G'])/2;Sbar=sym(Gbar);Obar=skew(Gbar)
 selfprod=-np.sum(T*(U['G']@U['G']-V['G']@V['G']))
 press=-np.sum(X*Y);vforce=NU*np.sum(T*(U['lapG']-V['lapG']))
 gloss=NU*np.sum((U['dG']-V['dG'])**2);Gamma=np.sum(T*T)/2
 dGamma=np.sum(T*DT);DG_native=U['native_DG']-V['native_DG'];dGamma_native=np.sum(T*DG_native)
 Rso=np.trace(X@(Obar@O+O@Obar));Sself=-2*np.trace(Sbar@X@X);Oself=2*np.trace(Sbar@O@O)
 # exact storage derivative; angular eigenvectors reported, eigenvalue degeneracy explicitly flagged.
 lx,ex=np.linalg.eigh(X);ly,ey=np.linalg.eigh(Y);align=(ex.T@ey)**2
 ds=U['u']-V['u'];y=x[0]-x[1];rho=np.linalg.norm(y);n=y/rho;q=n@ds;dp=ds-q*n;b=-q/rho
 da=U['a']-V['a'];R=np.dot(dp,dp)/rho**2+n@da/rho;Db=b*b-R
 Kmat=.25*np.eye(3)+3*np.outer(n,n);hh=hval(U['u'])-hval(V['u']);B=hh@Kmat@ds;Scrit=B/rho**3
 def force(a,c):return ((dh(U['u'])@a-dh(V['u'])@c)@Kmat@ds+hh@Kmat@(a-c))/rho**3
 pcrit=force(-U['gp'],-V['gp']);vcrit=force(NU*U['lap'],NU*V['lap']);ang=3*hh@(np.outer(dp,n)+np.outer(n,dp))@ds/rho**4
 geom=3*b*Scrit+ang;rate=pcrit+vcrit+geom
 native_rate=force(U['native_a'],V['native_a'])+geom
 f=B/(1+B);fp=1/(1+B)**2;clip_rate=fp*(pcrit+vcrit+ang)+3*b*f/rho**3
 omega=lambda G:np.array([G[2,1]-G[1,2],G[0,2]-G[2,0],G[1,0]-G[0,1]])
 row=dict(t=t,n=g.n,cut=g.cut,dt=dt,E=E,Z=Z,A2=A2,P=P,H=H,Hprime=Hprime,D=NU*A2,tail=g.tail(u),energy_error=E-E0+loss,energy_loss=loss,divergence=float(np.max(abs(g.dotk(u)))),
          x=x.tolist(),rho=rho,q=q,b=b,Db=Db,Theta=R/b**2 if b>1e-12 else None,transverse=np.dot(dp,dp)/rho**2,
          chord_pressure=-n@(U['gp']-V['gp'])/rho,chord_visc=NU*n@(U['lap']-V['lap'])/rho,
          Gamma=Gamma,GammaS=np.sum(X*X)/2,GammaO=np.sum(O*O)/2,self=selfprod,selfS=Sself,selfO=Oself,exchange=Rso,pressure=press,pressure_raw_contract=-press,visc_direct=vforce,grad_loss=gloss,grad_diffusion=vforce+gloss,grad_rate=dGamma,grad_rate_native=dGamma_native,
          grad_balance_error=dGamma-selfprod-press-vforce,grad_exchange_error=selfprod-Sself-Oself,split_error=np.sum(T*T)/2-np.sum(X*X)/2-np.sum(O*O)/2,poisson_trace_error=max(abs(np.trace(e['K'])+np.trace(e['G']@e['G'])) for e in endpoints),
          pressure_norm=float(np.linalg.norm(Y)),strain_norm=float(np.linalg.norm(X)),strain_eigs=lx.tolist(),pressure_eigs=ly.tolist(),strain_vectors=ex.tolist(),pressure_vectors=ey.tolist(),alignment=align.tolist(),eigen_contraction=(lx[:,None]*ly[None,:]*align).tolist(),eigen_gap=min(np.min(np.diff(lx)),np.min(np.diff(ly))),eigen_identity=float(press+np.sum(lx[:,None]*ly[None,:]*align)),
          vorticity_U=omega(U['G']).tolist(),vorticity_V=omega(V['G']).tolist(),
          B=B,Scrit=Scrit,A=rho*Scrit,crit_pressure=pcrit,crit_visc=vcrit,crit_ang=ang,crit_geom=geom,crit_rate=rate,crit_rate_native=native_rate,crit_clip=f/rho**3,crit_clip_rate=clip_rate,crit_complement=(B-f)/rho**3,crit_complement_rate=rate-clip_rate,
          speed_U=np.linalg.norm(U['u']),speed_V=np.linalg.norm(V['u']),material_accel_error=max(np.max(abs(e['a']-e['native_a'])) for e in endpoints),material_grad_error=max(np.max(abs(e['DG']-e['native_DG'])) for e in endpoints))
 if full_jet:
  deltaDK=U['DK']-V['DK'];deltaDKt=U['DKt']-V['DKt'];deltaDKa=U['DKa']-V['DKa']
  dp_strain=-np.sum(sym(DT)*Y);dp_local=-np.sum(X*tf(deltaDKt));dp_adv=-np.sum(X*tf(deltaDKa))
  ps_prime=dp_strain+dp_local+dp_adv
  nprime=-np.sum(DT*(U['G']@U['G']-V['G']@V['G']))-np.sum(T*(U['DG']@U['G']+U['G']@U['DG']-V['DG']@V['G']-V['G']@V['DG']))
  vprime=NU*(np.sum(DT*(U['lapG']-V['lapG']))+np.sum(T*(U['DlapG']-V['DlapG'])))
  Gamma_second=np.sum(DT*DT)+np.sum(T*(U['D2G']-V['D2G']))
  row.update(pressure_prime=ps_prime,pressure_prime_strain=dp_strain,pressure_prime_eulerian_Hessian=dp_local,pressure_prime_transport=dp_adv,self_prime=nprime,visc_prime=vprime,Gamma_second=Gamma_second,grad_second_error=Gamma_second-ps_prime-nprime-vprime)
 row.update(rawPressure=pcrit*rho**3,rawViscosity=vcrit*rho**3,rawAngular=ang*rho**3,rawRate=(pcrit+vcrit+ang)*rho**3,radial=3*b*Scrit,longPressure=float(-n@(U['gp']-V['gp'])),longViscosity=float(NU*n@(U['lap']-V['lap'])),longAcceleration=float(n@da),dperp=float(np.linalg.norm(dp)),axisResidual=float(max(np.max(abs(x[:,1:])),np.max(abs(U['u'][1:])),np.max(abs(V['u'][1:])))),pairU=U['u'].tolist(),pairV=V['u'].tolist(),pairGP_U=U['gp'].tolist(),pairGP_V=V['gp'].tolist(),pairLap_U=U['lap'].tolist(),pairLap_V=V['lap'].tolist(),pairSha=hashlib.sha256(x.tobytes()).hexdigest())
 row['hash']=hashlib.sha256(u.tobytes()).hexdigest()
 return row

def preflight():
    g=Grid(24,2);u=base.initial(g);x=base.XINIT.copy()
    old=orig_diag(g,u,x,0.,0.,g.energy(u)[0],.000125,True)
    p=orig_rhs(g,u);q=native_rhs(g,u)
    assert np.max(abs(p-q))<1e-11
    r1,e1=orig_step(g,u,x,.000125)
    Grid.rhs=native_rhs;Grid.at=native_at
    r2,e2=step(g,u,x,.000125)
    assert e1==e2==None
    assert np.max(abs(r1[0]-r2[0]))<1e-11
    assert np.max(abs(r1[1]-r2[1]))<1e-11
    assert abs(r1[2]-r2[2])<1e-12
    new=diag(g,u,x,0.,0.,g.energy(u)[0],.000125,False)
    keys=("H","Hprime","P","D","Gamma","pressure","self","grad_rate","crit_rate","crit_pressure","crit_visc","crit_ang","Db","chord_pressure","poisson_trace_error","rawPressure","rawRate","longPressure")
    errs={k:abs(new[k]-old[k])/max(1.,abs(old[k])) for k in keys}
    assert max(errs.values())<1.e-10,errs
    for k,v in base.EXPECTED.items():
        assert abs(new[k]-v)<1e-8*max(1.,abs(v)),(k,new[k],v)
    print("LOW_MEMORY_PREFLIGHT",json.dumps({"reference_Hprime":old["Hprime"],"streamed_Hprime":new["Hprime"],"scaled_diagnostic_errors":errs,"RK_field_maxdiff":float(np.max(abs(r1[0]-r2[0]))),"RK_pair_maxdiff":float(np.max(abs(r1[1]-r2[1])))}),flush=True)

# Predeclared dense observation grid before replay, never fitted after the result.
# Frozen forecast interval [.585,.592]; point .588295184 from historical secant only.
OBS=[.57,.58,.584,.586,.587]+[i/8000 for i in range(4700,4715)]+[.590,.5915,.592]
OBS=sorted(set(OBS))
CK=[.586,.5915]
def run(a):
    out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    z=np.load(a.resume);assert float(z['nu'])==NU
    g0=Grid(int(z['n']),a.workers);u0=z['u'];x=z['x'];t=float(z['t']);loss=float(z['loss']);E0=float(z['E0']);steps=int(z['steps'])
    assert hashlib.sha256(u0.tobytes()).hexdigest()==a.expected_sha
    assert abs(t-.5615)<1e-12
    assert a.n>=g0.n;g=Grid(a.n,a.workers);u=base.embed(u0,g0,g)
    del g0,u0,z
    dt=a.dt; rows=[]; transitions=[]; last={}; events=[]; max_tail=g.tail(u)
    checkpoints=[]
    def checkpoint(why):
        p=base.checkpoint(out,g,u,x,t,dt,loss,E0,steps,why)
        checkpoints.append(str(p));print("PAIR_SHA",t,hashlib.sha256(x.tobytes()).hexdigest(),flush=True)
    def observe():
        row=portable_floats(diag(g,u,x,t,loss,E0,dt,False))
        for key in ("rawPressure","rawRate","Hprime","H","crit_rate","longPressure","Db","b","grad_rate"):
            v=row[key]
            if key in last and last[key][1]*v<0:events.append(dict(key=key,bracket=[last[key][0],t],signs=[last[key][1],v]))
            if v!=0:last[key]=(t,v)
        rows.append(row)
        with (out/"trace.jsonl").open("a") as f:f.write(json.dumps(row)+"\n")
        keys=("t","n","dt","H","Hprime","P","D","E","Z","Gamma","rawPressure","rawRate","rawAngular","rawViscosity","Scrit","crit_rate","crit_pressure","crit_visc","crit_ang","crit_geom","radial","longPressure","longViscosity","rho","q","b","Db","Theta","B","A","tail","energy_error","energy_loss","grad_balance_error","material_accel_error","material_grad_error","hash","pairSha","speed_U","speed_V","axisResidual")
        print("TRACE",json.dumps({k:row[k] for k in keys}),flush=True)
    observe();checkpoint("initial or resume")
    obs=[v for v in OBS if v>t+1e-12 and v<=a.T+1e-12];idx=0;reason="target"
    if not obs or abs(obs[-1]-a.T)>1e-12:obs.append(a.T)
    start=time.monotonic()
    while t<a.T-1e-12:
        if time.monotonic()-start>a.seconds:reason="wall_budget";break
        if g.tail(u)>=base.PRE:reason="spectral_capacity_prethreshold";break
        target=obs[idx];h=min(dt,target-t,a.T-t)
        if h<1e-13:idx+=1;continue
        result,err=step(g,u,x,h)
        if err:
            if err=="CFL":
                dt/=2;transitions.append({"t":t,"dt":dt,"why":"CFL rejected, not accepted"});print("DT_HALVE",json.dumps(transitions[-1]),flush=True);continue
            reason="rejected trial not accepted: "+err;break
        u,x,dL,sTail=result;t+=h;steps+=1;loss+=dL;max_tail=max(max_tail,sTail)
        if abs(t-target)<1e-11:
            t=target;observe()
            if any(abs(t-c)<1e-12 for c in CK):checkpoint("preregistered event replay holdpoint")
            idx+=1
    if abs(rows[-1]["t"]-t)>1e-11:observe()
    checkpoint(reason)
    summary={"reason":reason,"accepted":t,"n":g.n,"dt":dt,"steps":steps,"max_tail":max_tail,"events":events,"transitions":transitions,"forecast_interval":[.585,.592],"forecast_point":.5882951840697401,"first":rows[0],"last":rows[-1]}
    (out/"summary.json").write_text(json.dumps(summary,indent=2))
    print("DONE",json.dumps({k:v for k,v in summary.items() if k not in ("first","last")}),flush=True)
if __name__=="__main__":
    if "--preflight" in sys.argv:preflight();raise SystemExit(0)
    Grid.rhs=native_rhs;Grid.at=native_at
    p=argparse.ArgumentParser()
    p.add_argument("--n",type=int,required=True);p.add_argument("--dt",type=float,required=True)
    p.add_argument("--T",type=float,default=.592);p.add_argument("--seconds",type=int,default=6600)
    p.add_argument("--workers",type=int,default=2);p.add_argument("--out",required=True)
    p.add_argument("--resume",required=True);p.add_argument("--expected-sha",required=True)
    run(p.parse_args())
