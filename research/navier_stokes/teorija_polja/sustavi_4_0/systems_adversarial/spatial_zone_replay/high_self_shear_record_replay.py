#!/usr/bin/env python3
"""Independent full spectral replay of archived first two shear doublings.
Run with data directories as arguments. Mean convention on [0,2pi]^3,
not R^3 continuum certification. Preserve all archived time steps/returns.
Output both exact record normalization and observed-crossing normalization."""
import numpy as np, json, hashlib, pathlib, sys
from scipy import fft
from scipy.integrate import simpson
from scipy import __version__ as scipy_version

def digest(p): return hashlib.sha256(p.read_bytes()).hexdigest()
for d in sys.argv[1:]:
    p=pathlib.Path(d)
    param=dict(s.split('=',1) for s in (p/'parameters.txt').read_text().splitlines() if '=' in s)
    n=int(param['N']); K=int(param['K']); nu=float(param['nu'])
    h=np.genfromtxt(p/'history.csv',delimiter=',',names=True)
    rec=np.genfromtxt(p/'records.csv',delimiter=',',names=True); ids=rec['k'].astype(int)
    def read(path):
        a=np.fromfile(path,dtype='<c16').reshape(2*K+1,2*K+1,K+1,4)
        U=np.zeros((3,n,n,n//2+1),complex)
        q=np.arange(-K,K+1)%n; ix=np.ix_(q,q,np.arange(K+1))
        for i,j in enumerate((2,1,0)): U[i][ix]=a[:,:,:,j]
        return U
    k=np.array(np.broadcast_arrays(fft.fftfreq(n,1/n)[:,None,None],fft.fftfreq(n,1/n)[None,:,None],fft.rfftfreq(n,1/n)[None,None,:]))
    l=np.sum(k*k,axis=0); mask=(np.max(abs(k),axis=0)<=K)&(l>0)
    wt=np.full(l.shape,2.); wt[:,:,0]=1; wt[:,:,-1]=1
    def ip(a,b,w): return float(np.sum(w*np.sum((a.conj()*b).real,axis=0)))
    def pr(g): return (g-k*np.sum(k*g,axis=0)/np.where(l,l,1))*mask
    def FF(v): return fft.rfftn(v,axes=(-3,-2,-1),norm='forward',workers=1)
    def II(v): return fft.irfftn(v,s=(n,n,n),axes=(-3,-2,-1),norm='forward',workers=1)
    def cross(a,b): return np.cross(a,b,axisa=0,axisb=0,axisc=0)
    def N(u): return pr(FF(cross(II(u),II(1j*cross(k,u)))))
    def rhs(u): return N(u)-nu*l*u
    u=read(p/'record_0.f64'); result=[]; maxZerr=0.; maxYerr=0.; cp=[]
    for j in range(len(ids)-1):
        a,b=ids[j:j+2]
        ks=[.5,1,1.5,2,4] # .5 as intentionally trivial/inactive-cut adversarial control
        rr=.5*h['Z'][a]; target=.5*h['Z'][0]*2**j
        kk=[s*2**(.4*j) for s in ks]
        vals=np.zeros((b-a+1,len(ks),8))
        for z in range(a,b+1):
            nn=N(u); pfull=ip(u,nn,wt*l); viscfull=nu*ip(u,u,wt*l*l)
            Z=ip(u,u,wt*l); maxZerr=max(maxZerr,abs(Z-h['Z'][z]))
            maxYerr=max(maxYerr,abs(2*(pfull-viscfull)-h['Y'][z]))
            for a0,cut in enumerate(kk):
                v=u*(l>cut*cut); pself=ip(v,N(v),wt*l)
                viscH=nu*ip(v,v,wt*l*l); pH=ip(v,nn,wt*l)
                vals[z-a,a0]=[pself-viscH,pself,viscH,pfull-pself,viscfull-viscH,pH-viscH,pfull-viscfull,ip(v,v,wt*l)/2]
            if z==b:
                rref=read(p/f'record_{j+1}.f64')
                er=np.sqrt(ip(u-rref,u-rref,wt*(1+l)**2)/ip(rref,rref,wt*(1+l)**2)); cp.append(float(er)); break
            dt=h['t'][z+1]-h['t'][z]
            f=nn-nu*l*u; g=rhs(u+dt*f); q=rhs(u+.25*dt*(f+g)); u=pr(u+dt/6*(f+g+4*q))
        ts=h['t'][a:b+1]
        tr=np.trapezoid(vals,x=ts,axis=0); sm=simpson(vals,x=ts,axis=0)
        exact_tr=tr/target; exact_sm=sm/target
        result.append(dict(j=j,t=[float(ts[0]),float(ts[-1])],R_observed=float(rr),R_exact=float(target),
            cut0=ks,cut=kk,cols=['S','Pself','Dhigh','Pother','Dlow','Yhigh','Yfull','Zhigh_time_integral'],
            exact_tr=exact_tr.tolist(),exact_sm=exact_sm.tolist(),
            error_tr=abs(exact_tr[:,0]-1).tolist(),error_sm=abs(exact_sm[:,0]-1).tolist(),
            observed_tr=(tr/rr).tolist(),observed_sm=(sm/rr).tolist(),
            negativeY=int(np.sum(h['Y'][a:b+1]<0)),belowR=int(np.sum(h['Z'][a:b+1]<h['Z'][a]-1e-10))))
    snapshots=[]
    for j in range(len(ids)-1):
        u=read(p/f'record_{j+1}.f64'); cut=2**(.4*j); v=u*(l>cut*cut)
        # Stored zyx both coordinates and vectors: physical curl is a pseudovector.
        curl=-1j*cross(k,v)
        U=ip(v,v,wt); G=ip(v,v,wt*l); A=ip(v,v,wt*l*l); C=ip(v,curl,wt); J=ip(l*v,curl,wt)
        if U==0 or G==0 or A==0: continue
        # All audited snapshots nondegenerate. Fall back to normalized Gram pseudoinverse for exact degeneracy.
        den=G-C*C/U
        DH2=A-G*G/U-(J-C*G/U)**2/den if den>1e-13*G else A-np.array([G,J])@np.linalg.pinv(np.array([[U,C],[C,G]]))@np.array([G,J])
        DH2=max(0.,float(DH2)); b2=DH2/A; a02=max(0.,1-C*C/(U*G)); a12=max(0.,1-J*J/(G*A))
        F=pr(FF(cross(II(v),II(-curl)))); P=ip(l*v,F,wt); Fn=np.sqrt(ip(F,F,wt))
        gamma=P/(Fn*np.sqrt(DH2)) if Fn and DH2 else 0.; kap=max(gamma,0)*np.sqrt(b2*a02)
        gram=np.linalg.det([[U,C,G],[C,G,J],[G,J,A]])/(U*G*A)
        omega=II(curl); zp=np.sum(omega**2,axis=0)/2; visc=nu*np.sum(II(l*v)**2,axis=0);prod=np.zeros_like(zp)
        for i in range(3):
            for b in range(3): prod+=omega[i]*omega[b]*II(1j*k[b]*v[i])
        top=zp>=np.quantile(zp,.8) # retain all ties; report actual label fraction
        snapshots.append(dict(j=j,cut=cut,U=U,G=G,A=A,C=C,J=J,DH2=DH2,beta2=b2,a02=a02,a12=a12,P=P,F_norm=float(Fn),gamma=float(gamma),kappa=float(kap),Gram=float(gram),gram_check=float(gram-b2*a02),top_fraction=float(top.mean()),zshare=float(zp[top].sum()/zp.sum()),top_P=float(np.mean(prod*top)),top_D=float(np.mean(visc*top)),other_P=float(np.mean(prod*~top)),other_D=float(np.mean(visc*~top)),P_direct=float(prod.mean()),D_direct=float(visc.mean())))
    files=['parameters.txt','history.csv','records.csv']+[f'record_{j}.f64' for j in range(len(ids))]
    print(json.dumps(dict(d=d,N=n,nu=nu,parameters=param,results=result,
        cumulative_abs_error_tr=np.sum([r['error_tr'] for r in result],axis=0).tolist(),
        cumulative_abs_error_sm=np.sum([r['error_sm'] for r in result],axis=0).tolist(),
        maxZerr=float(maxZerr),maxYerr=float(maxYerr),checkpoint_relative_H2=cp,
        dt_sha256=hashlib.sha256(np.diff(h['t'][:ids[-1]+1]).astype('<f8').tobytes()).hexdigest(),snapshots=snapshots,
        sha={f:digest(p/f) for f in files},numpy=np.__version__,scipy=scipy_version)),flush=True)
