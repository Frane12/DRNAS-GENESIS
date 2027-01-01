"""Simultaneous signed component/pair/triple ledger for the *same* CORE state.
All averages over periodic physical box. Dealiasing remainder explicitly retained.
"""
import json,sys,argparse
from pathlib import Path
from jojo_disjoint import *
from scipy.fft import fftn,ifftn
def audit(a,k,q,mask,nu,lens,t):
    n=np.array(a.shape[1:]); m=2*n
    # Double padding: preserves both product modes and weighted cubic/quartic moments.
    kn=np.array(np.meshgrid(*[np.rint(np.fft.fftfreq(x,1/x)) for x in m],indexing='ij'))
    K=kn*lens[:,None,None,None]; Q=np.sum(K*K,0);axes=(-3,-2,-1)
    idx=np.ix_(*[np.rint(np.fft.fftfreq(x,1/x)).astype(int)%y for x,y in zip(n,m)])
    def pad(x):
        y=np.zeros(x.shape[:-3]+tuple(m),complex);y[(...,)+idx]=x;return y
    def inv(x):return ifftn(x,axes=axes,norm='forward').real
    def fft(x):return fftn(x,axes=axes,norm='forward')
    def grad(x):return inv(1j*x[...,None,:,:,:]*K)
    def mv(A,x):return np.einsum('ij...,j...->i...',A,x)
    def dot(x,y):return np.sum(x*y,axis=0)
    def sym(A):return (A+A.swapaxes(0,1))/2
    def mean(x):return float(x.mean())
    U=pad(a);Ut=pad(physics.rhs(a,k,q,mask,nu));W=1j*physics.cross(K,U);Wt=1j*physics.cross(K,Ut)
    u=inv(U);w=inv(W);A=grad(U);B=grad(W);S=sym(A)
    adv=fft(mv(A,u));advw=fft(mv(B,u));stretch=fft(mv(A,w))
    ph=fft(np.einsum('ij...,ji...->...',A,A))/np.where(Q,Q,1);ph[0,0,0]=0
    err=Ut+adv+1j*K*ph+nu*Q*U;errw=1j*physics.cross(K,err)
    cuts=[0,2,4,6,8,10,12];bm=[(Q>=c*c)&(Q<cuts[i+1]**2) if i+1<len(cuts) else Q>=c*c for i,c in enumerate(cuts)]
    assert np.all(np.sum(bm,0)==1)
    us=[];ws=[];As=[];Bs=[];uts=[];wts=[];cs=[];cws=[];ss=[];es=[];ews=[];ps=[]
    for b in bm:
        ui=inv(U*b);wi=inv(W*b);Ai=grad(U*b);Bi=grad(W*b)
        us.append(ui);ws.append(wi);As.append(Ai);Bs.append(Bi);uts.append(inv(Ut*b));wts.append(inv(Wt*b))
        cs.append(inv(adv*b)-mv(Ai,u));cws.append(inv(advw*b)-mv(Bi,u));ss.append(inv(stretch*b));es.append(inv(err*b));ews.append(inv(errw*b));ps.append(inv(ph*b))
    us,ws,As,Bs,uts,wts,cs,cws,ss,es,ews,ps=map(np.asarray,(us,ws,As,Bs,uts,wts,cs,cws,ss,es,ews,ps))
    npts=np.prod(m)
    def mat(X,Y,weight=1):
        return X.reshape(7,-1)@((Y*weight).reshape(7,-1)).T/npts
    def sy(X,Y,weight=1):
        z=mat(X,Y,weight);return (z+z.T)/2
    # Component-resolved ledger, keeping ALL ordered band pairs; sum components only at end.
    X,Y,Z=np.meshgrid(*[2*np.pi*np.arange(h)/h for h in m],indexing='ij');P=[X,Y,Z]
    # Full local production tensor M_ij = omega_i S_ij omega_j.
    # No eigenframe choice and no singular denominators at zero/colliding eigenvalues.
    At=grad(Ut);St=sym(At);wt=inv(Wt);HH=grad(1j*K*ph)
    Om=(A-A.swapaxes(0,1))/2
    SQ=np.einsum('ik...,kj...->ij...',S,S);OQ=np.einsum('ik...,kj...->ij...',Om,Om)
    Sw=mv(S,w);Ee=sym(grad(err));we=inv(errw)
    def outerS(v,T,z):return v[:,None]*T*z[None,:]
    MP=outerS(w,S,w)
    MPt=outerS(wt,S,w)+outerS(w,St,w)+outerS(w,S,wt)
    MPstretch=outerS(Sw,S,w)+outerS(w,S,Sw)
    MPdeform=-outerS(w,SQ+OQ,w);MPpressure=-outerS(w,HH,w)
    MPres=outerS(we,S,w)+outerS(w,Ee,w)+outerS(w,S,we)
    MPcross=np.zeros_like(MP)
    for l in range(3):
        dS=sym(grad(1j*K[l]*U));dw=B[:,l]
        MPcross-=2*nu*(outerS(dw,dS,w)+outerS(w,dS,dw)+outerS(dw,S,dw))
    zones=[]
    for signs in [(0,0,0)]+[(i,j,l) for i in [-1,1] for j in [-1,1] for l in [-1,1]]:
        if signs==(0,0,0):g=np.ones(tuple(m));dg=np.zeros((3,)+tuple(m));lap=np.zeros(tuple(m))
        else:
            fac=[(1+s*np.cos(p))/2 for s,p in zip(signs,P)];g=fac[0]*fac[1]*fac[2]
            dg=np.array([-signs[i]*lens[i]*np.sin(P[i])/2*fac[(i+1)%3]*fac[(i+2)%3] for i in range(3)])
            lap=sum(-signs[i]*lens[i]**2*np.cos(P[i])/2*fac[(i+1)%3]*fac[(i+2)%3] for i in range(3))
        advg=dot(u,dg);heatg=nu*lap
        eparts=[];zparts=[]
        # Pressure by component includes interior pressure strain exchange; global sum is zero.
        gradp=np.array([inv(1j*K*ph*b) for b in bm])
        for c in range(3):
            ek=[.5*mat(us[:,c],us[:,c],g),sy(us[:,c],uts[:,c],g),
                .5*mat(us[:,c],us[:,c],advg),.5*mat(us[:,c],us[:,c],heatg),
                -sy(us[:,c],cs[:,c],g),-sy(us[:,c],gradp[:,c],g),
                -nu*mat(As[:,c],As[:,c],g),sy(us[:,c],es[:,c],g)]
            zk=[.5*mat(ws[:,c],ws[:,c],g),sy(ws[:,c],wts[:,c],g),
                .5*mat(ws[:,c],ws[:,c],advg),.5*mat(ws[:,c],ws[:,c],heatg),
                -sy(ws[:,c],cws[:,c],g),sy(ws[:,c],ss[:,c],g),
                -nu*mat(Bs[:,c],Bs[:,c],g),sy(ws[:,c],ews[:,c],g)]
            eparts.append(ek);zparts.append(zk)
        eparts,zparts=np.array(eparts),np.array(zparts)
        pressure_flux=sum(sy(ps,us[:,c],dg[c]) for c in range(3))
        pressure_exchange=eparts[:,5].sum(0)-pressure_flux
        prod=np.array([mean(g*w[i]*S[i,i]*w[i]) for i in range(3)]+[mean(2*g*w[i]*S[i,j]*w[j]) for i,j in [(0,1),(0,2),(1,2)]])
        PM=np.array([np.mean(x,axis=(-3,-2,-1)) for x in [g*MP,g*MPt,advg*MP,heatg*MP,g*MPstretch,g*MPdeform,g*MPpressure,g*MPcross,g*MPres]])
        zones.append(dict(Ptensor=PM.tolist(),Ptensor_close=float(np.max(abs(PM[1]-PM[2:].sum(0)))),signs=signs,E=eparts.tolist(),Z=zparts.tolist(),P=prod.tolist(),E_close=float(np.max(abs(eparts[:,1]-eparts[:,2:].sum(1)))),Z_close=float(np.max(abs(zparts[:,1]-zparts[:,2:].sum(1)))),pressure_flux=pressure_flux.tolist(),pressure_internal_close=float(np.max(abs(pressure_exchange)))))
    # Every nonlinear interaction indexed by recipient component c, source band j, advector k.
    TE=np.empty((3,7,7,7));TZ=TE.copy();SZ=TE.copy()
    for h in range(7):
        au=np.einsum('bij...,j...->bi...',As,us[h]);aw=np.einsum('bij...,j...->bi...',Bs,us[h]);sw=np.einsum('ij...,bj...->bi...',As[h],ws)
        for c in range(3):
            TE[c,:,:,h]=-mat(us[:,c],au[:,c]);TZ[c,:,:,h]=-mat(ws[:,c],aw[:,c]);SZ[c,:,:,h]=mat(ws[:,c],sw[:,c])
    E=np.array(zones[0]['E']);ZZ=np.array(zones[0]['Z'])
    directE=np.array([np.sum(np.real(np.conj(U)*(Ut+nu*Q*U))*b) for b in bm])
    directZ=np.array([np.sum(np.real(np.conj(W)*(Wt+nu*Q*W))*b) for b in bm])
    eerr=float(np.max(abs(TE.sum((0,2,3))-directE)))
    zerr=float(np.max(abs((TZ+SZ).sum((0,2,3))-directZ)))
    ret=dict(t=t,N=n.tolist(),zones=zones,TE=TE.tolist(),TZ=TZ.tolist(),SZ=SZ.tolist(),directE=directE.tolist(),directZ=directZ.tolist(),triad_E_close=eerr,triad_Z_close=zerr,TE_antisym=float(np.max(abs(TE+TE.swapaxes(1,2)))),TZ_antisym=float(np.max(abs(TZ+TZ.swapaxes(1,2)))),zone_E_close=float(np.max(abs(E-sum(np.array(x['E']) for x in zones[1:])))),zone_Z_close=float(np.max(abs(ZZ-sum(np.array(x['Z']) for x in zones[1:])))),projection_residual=float(np.sqrt(np.sum(abs(err)**2))),P_close=abs(sum(zones[0]['P'])-mean(dot(w,mv(S,w)))))
    print('ledger',t,'E/Z',max(x['E_close'] for x in zones),max(x['Z_close'] for x in zones),'triad',eerr,zerr,'partition',ret['zone_E_close'],ret['zone_Z_close'],'P tensor',max(x['Ptensor_close'] for x in zones),flush=True)
    return ret
def run_ledger(case,N,dt,T,nu,eps,amp,seed,times,out):
    if case=='pre_oblique':
        N=np.array(N);lens=np.sqrt([3.,2.,6.]);kn=np.array(np.meshgrid(*[np.rint(np.fft.fftfreq(n,1/n)) for n in N],indexing='ij'));k=kn*lens[:,None,None,None];q=np.sum(k*k,0);mask=np.all(abs(kn)<=((N-1)//3)[:,None,None,None],axis=0)
    else:k,q,mask=physics.grid(N[0]);N=N[0];lens=np.ones(3)
    a=ic(case,N,eps,amp,k,q,mask,seed);wanted={round(t/dt) for t in times};res=[]
    def f(a):return physics.rhs(a,k,q,mask,nu)
    for i in range(round(T/dt)+1):
        if i in wanted:
            res.append(audit(a,k,q,mask,nu,lens,i*dt));Path(out).write_text(json.dumps(res,separators=(',',':'),allow_nan=False))
        if i==round(T/dt):break
        x=f(a);y=f(a+dt*x/2);z=f(a+dt*y/2);r=f(a+dt*z);a=physics.project(a+dt*(x+2*y+2*z+r)/6,k,q,mask)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--case',default='mixed');p.add_argument('--N',type=int,nargs='+',default=[24]);p.add_argument('--dt',type=float,default=.01);p.add_argument('--T',type=float,default=.4);p.add_argument('--nu',type=float,default=.02);p.add_argument('--eps',type=float,default=.002);p.add_argument('--amp',type=float,default=1);p.add_argument('--seed',type=int,default=4);p.add_argument('--times',type=float,nargs='+',required=True);p.add_argument('--out',required=True);v=p.parse_args();run_ledger(v.case,v.N,v.dt,v.T,v.nu,v.eps,v.amp,v.seed,v.times,v.out)
