"""JOJO follow-through on actual full periodic NS trajectories.
Unchanged CORE 0.41.26 FFT RHS; independent signed spectral budgets at
all four RK stages, optional full CORE Field/NEMESIS audit at events.
"""
import argparse,json,os,sys,time
from pathlib import Path
for e in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[e]='1'
import numpy as np
REPO=Path(os.environ.get("DRNAS_REPO","/tmp/drnas_core_discovery"))
ENGINE=REPO/"research/navier_stokes/teorija_polja/ns_research/engine"
sys.path.insert(0,str(ENGINE));sys.path.insert(0,str(REPO/"runtime/core/integration"))
from fluid3d.core import Field
import physics_first as physics
def ic(case,n,eps,amplitude,k,q,mask,seed=17):
    if case=='pre_oblique':
        n=np.array(n);X,Y,Z=np.meshgrid(*[2*np.pi*np.arange(a)/a for a in n],indexing='ij')
        beta=float(seed)
        u=amplitude*np.array([np.sin(Y)+eps*np.cos(Z),eps*(np.sin(X)+np.sin(Z)),np.sin(X+beta*np.sin(Y))])
        a=physics.project(physics.fft(u),k,q,mask);a[:,0,0,0]=0;return a
    if case!='oblique':return physics.initial(dict(n=n,case=case,amplitude=amplitude,seed=seed),k,q,mask)
    x,y,z=np.meshgrid(*[2*np.pi*np.arange(n)/n]*3,indexing='ij')
    X=x+y+z;Y=x-y;Z=x+y-2*z
    E=np.array([[1,1,1],[1,-1,0],[1,1,-2]],float)/np.sqrt([3,2,6])[:,None]
    u=amplitude*np.einsum("ji,j...->i...",E,np.array([np.sin(Y)+eps*np.cos(Z),eps*(np.sin(X)+np.sin(Z)),np.sin(X)]))
    a=physics.project(physics.fft(u),k,q,mask);a[:,0,0,0]=0;return a
def analyze(t,z,net,cum,threshold):
    # Detect completed high band peak->trough->peak cycles, with actual sampled maxima.
    # A sampled rise from near zero is not a recovery. Cumulative actual signed budget
    # follows the same state and accounts for both signs; no resetting.
    p=[]
    if len(z)>1 and z[1]<z[0]:p.append((0,'max'))
    for i in range(1,len(z)-1):
        if z[i]>=z[i-1] and z[i]>z[i+1]:p.append((i,'max'))
        elif z[i]<=z[i-1] and z[i]<z[i+1]:p.append((i,'min'))
    events=[]
    for k0 in range(len(p)-1):
        a,ka=p[k0];b,kb=p[k0+1]
        if ka!='max' or kb!='min':continue
        drop=z[a]-z[b]
        if drop<=max(threshold,0.01*z[a]):continue
        c=len(z)-1;complete=False
        if k0+2<len(p) and p[k0+2][1]=='max':c=p[k0+2][0];complete=True
        gain=z[c]-z[b];rec=gain/drop
        cross=np.where(z[b:c+1]>=z[a])[0]
        events.append(dict(peak_t=float(t[a]),trough_t=float(t[b]),next_t=float(t[c]),complete_peak=complete,
                           peak=float(z[a]),trough=float(z[b]),next=float(z[c]),drop=float(drop),gain=float(gain),
                           recovery_ratio=float(rec),full_recovery=bool(rec>=1),
                           crossing_t=float(t[b+cross[0]]) if len(cross) else None,
                           recovery_stage_net=float(cum[c]-cum[b])))
    return events
def run(case,N,dt,T,nu,eps,amp,out,audit_times=None,seed=17):
    if case=='pre_oblique':
        N=np.array(N,dtype=int);lens=np.sqrt([3.,2.,6.]);kn=np.array(np.meshgrid(*[np.rint(np.fft.fftfreq(n,1/n)) for n in N],indexing='ij'));k=kn*lens[:,None,None,None];q=np.sum(k*k,0);K=(N-1)//3;mask=np.all(abs(kn)<=K[:,None,None,None],axis=0);edge=mask&np.any(abs(kn)>=.8*K[:,None,None,None],axis=0)
        dx=2*np.pi/(N*lens)
    else:
        k,q,mask=physics.grid(N);edge=mask&(np.max(abs(k),axis=0)>=.8*np.max(abs(k[:,mask])));dx=np.ones(3)*2*np.pi/N
    a=ic(case,N,eps,amp,k,q,mask,seed)
    cuts=[0,2,4,6,8,10,12]
    bm=np.array([((q>=c*c)&(q<cuts[i+1]**2)&mask) if i+1<len(cuts) else ((q>=c*c)&mask) for i,c in enumerate(cuts)])
    assert np.array_equal(bm.sum(0),mask.astype(int))
    # Store only disjoint channels as primitives. Tail sums are derived.
    tails=lambda x:np.flip(np.cumsum(np.flip(x,axis=-1),axis=-1),axis=-1)
    def mass(a):
        s=np.sum(abs(a)**2,axis=0);zs=.5*np.array([np.sum(q*s*b) for b in bm]);es=.5*np.array([np.sum(s*b) for b in bm]);return tails(zs),float(.5*s.sum()),zs,es
    z0,E0,zdis0,edis0=mass(a);Q0=z0[0]
    def drv(a):
        R=physics.rhs(a,k,q,mask,nu);Nlin=R+nu*q*a
        s=np.sum(abs(a)**2,axis=0);epi=np.real(np.sum(np.conj(a)*Nlin,axis=0));eloss=nu*q*s;pi=q*epi;loss=q*eloss
        vals=np.array([[np.sum(v*b) for b in bm] for v in (pi,loss,epi,eloss)])
        return R,vals
    def audit_state(a,R,field,t):
        u=physics.inv(a);w=physics.inv(1j*physics.cross(k,a));A=physics.inv(1j*a[:,None]*k[None]);S=(A+A.swapaxes(0,1))/2;Sw=np.einsum('ij...,j...->i...',S,w)
        P=physics.dot(w,Sw);Z=physics.dot(w,w)/2;D=float(nu*np.sum(q*abs(1j*physics.cross(k,a))**2));e0=float(abs(np.real(np.conj(a)*R).sum()+2*nu*Z))
        adv=-physics.fft(np.einsum('j...,ij...->i...',u,A))*mask
        qq=physics.fft(np.einsum('ij...,ji...->...',A,A))*mask;qq[0,0,0]=0;ph=qq/np.where(q,q,1)
        res=physics.err(R+nu*q*a,adv-1j*k*ph)
        j=field.observe(a,k,nu,None)
        assert abs(j['P']-P)<1e-8*max(1,abs(P))
        return dict(t=t,Z=Z,P=P,D=D,energy_identity=e0,pressure_momentum=res,trace_error=j['trace_error'],poisson_error=j['poisson_error'],
                    cartesian=j['cartesian'],principal=j['principal'],pressure_work=j['work'],projection_work=j['projection_work'],
                    Q=j['Q'],total_work=j['total_work'],peak=j['peak'])
    field=None if audit_times is None else Field(N)
    assert case!='pre_oblique' or field is None
    wanted=set() if audit_times is None else {round(t/dt) for t in audit_times}
    audits=[];rows=[];cumulative=np.zeros((4,len(cuts)));start=time.time();R,values=drv(a)
    for i in range(round(T/dt)+1):
        z,E,zdis,edis=mass(a);tail=float(np.sum(q*np.sum(abs(a)**2,axis=0)*edge)/(2*z[0]));adv_cfl=float(dt*np.max(np.sum(np.abs(physics.inv(a))/dx[:,None,None,None],axis=0)))
        rows.append(dict(t=i*dt,Z=z.tolist(),E=E,Pi=tails(values[0]).tolist(),D=tails(values[1]).tolist(),cumPi=tails(cumulative[0]).tolist(),cumD=tails(cumulative[1]).tolist(),disjoint_Z=zdis.tolist(),disjoint_E=edis.tolist(),disjoint_rates=values.tolist(),disjoint_cumulative=cumulative.tolist(),tail=tail,cfl=adv_cfl))
        if i in wanted:audits.append(audit_state(a,R,field,i*dt))
        if i==round(T/dt):break
        b,vb=drv(a+dt*R/2);c,vc=drv(a+dt*b/2);d,vd=drv(a+dt*c)
        cumulative+=dt*(values+2*vb+2*vc+vd)/6
        a=physics.project(a+dt*(R+2*b+2*c+d)/6,k,q,mask)
        R,values=drv(a)
        if i%50==49:print(case,N,nu,eps,amp,round((i+1)*dt,4),round(mass(a)[0][0]/Q0,5),round(time.time()-start,1),flush=True)
    t=np.array([r['t'] for r in rows]);z=np.array([r['Z'] for r in rows]);net=np.array([np.array(r['Pi'])-np.array(r['D']) for r in rows]);cum=np.array([np.array(r['cumPi'])-np.array(r['cumD']) for r in rows]);cl=z-z[0]-cum
    records=[];j=1
    for i in range(1,len(t)):
        if z[i,0]>=2**j*Q0:
            while z[i,0]>=2**j*Q0:
                records.append(dict(record=j,t=float(t[i]),ratio=float(z[i,0]/Q0)));j+=1
    bands=[]
    for l,K in enumerate(cuts):
        both=(net[:-1,0]<-1e-9)&(net[1:,0]<-1e-9)&(net[:-1,l]>1e-9)&(net[1:,l]>1e-9)
        band=dict(K=K,Z0=float(z[0,l]),Z_end=float(z[-1,l]),Z_max=float(z[:,l].max()),peak_t=float(t[np.argmax(z[:,l])]),
                  signed_net_total=float(cum[-1,l]),positive_while_total_decline_time=float(np.diff(t)[both].sum()),
                  positive_while_total_decline_dose=float(np.diff(cum[:,l])[both].sum()),
                  max_closure_over_Z0=float(np.max(abs(cl[:,l]))/Q0),
                  cycles=analyze(t,z[:,l],net[:,l],cum[:,l],1e-8*Q0))
        bands.append(band)
    data=dict(case=case,N=N.tolist() if isinstance(N,np.ndarray) else N,dt=dt,T=T,nu=nu,eps=eps,amp=amp,seed=seed,cuts=cuts,disjoint_columns=["PiZ","DZ","PiE","DE"],records=records,initial_Z=Q0,initial_E=E0,
              max_tail=max(r["tail"] for r in rows),max_cfl=max(r["cfl"] for r in rows),max_visc_cfl=float(dt*nu*q[mask].max()),
              bands=bands,audits=audits,rows=rows,max_energy_nonlinear_sum=float(max(abs(sum(r["disjoint_rates"][2])) for r in rows)),max_disjoint_energy_closure=float(max(np.max(abs(np.array(r["disjoint_E"])-edis0-np.array(r["disjoint_cumulative"][2])+np.array(r["disjoint_cumulative"][3])))/E0 for r in rows)),max_disjoint_enstrophy_closure=float(max(np.max(abs(np.array(r["disjoint_Z"])-zdis0-np.array(r["disjoint_cumulative"][0])+np.array(r["disjoint_cumulative"][1])))/Q0 for r in rows)))
    Path(out).write_text(json.dumps(data,separators=(',',':'),allow_nan=False)+"\n")
    print(case,N,nu,eps,amp,'records',records,'tail',data['max_tail'],'cycles',[(b['K'],len(b['cycles']),sum(x['full_recovery'] for x in b['cycles'])) for b in bands],flush=True)
    return data
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument('--case',default='mixed');p.add_argument('--N',type=int,nargs='+',default=[32]);p.add_argument('--dt',type=float,default=.02);p.add_argument('--T',type=float,default=4.);p.add_argument('--nu',type=float,default=.02);p.add_argument('--eps',type=float,default=.15);p.add_argument('--amp',type=float,default=1.);p.add_argument('--seed',type=int,default=17);p.add_argument('--out',required=True);p.add_argument('--audit',nargs='*',type=float);a=p.parse_args();run(a.case,a.N if a.case=='pre_oblique' else a.N[0],a.dt,a.T,a.nu,a.eps,a.amp,a.out,a.audit,a.seed)
