"""Classical linearized Fourier-mode dynamics of GENESIS 0.13.
Homogeneous, externally driven time-varying background. Not a material device.
Usage: python wave_transfer.py [path_to_genesis_0_13] > wave_results.json
"""
import sys,json,math
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
ROOT=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent/'DRNAS_GENESIS_0_13'
sys.path.insert(0,str(ROOT))
from unknown_search import candidate,Q,der,hess
from repair_search import direction_blocks
m=candidate(Q(1,4),Q(7,8),1,Q(4),Q(4))
a=float(m['a']); k=2*np.pi; ramp_time=16.; start=1/8; finish=15/16
poly={name:np.polynomial.Polynomial(list(map(float,m[name]))) for name in ('w','C1','C2')}
for name in ('w','C2'):poly[name+'d']=poly[name].deriv()
I=np.eye(2)

def coefficients(s,theta,sd=0.,td=0.):
    n=np.array([np.cos(theta),np.sin(theta)]);t=np.array([-n[1],n[0]])
    P=np.outer(n,n);Pd=td*(np.outer(t,n)+np.outer(n,t))
    f=.5+a*poly['C1'](s); f2=a*poly['C2'](s); f3=a*poly['C2d'](s);w=poly['w'](s);wd=poly['wd'](s)
    kp=2*f+4*s*f2;kt=2*f;gp=2*f;gt=2*f-2*a*s*w
    K=kt*I+(kp-kt)*P; G=gt*I+(gp-gt)*P
    Ki=I/kt+(1/kp-1/kt)*P
    Kd=sd*(2*f2*I+4*(f2+s*f3)*P)+4*s*f2*Pd
    Gd=sd*((2*f2-2*a*(w+s*wd))*I+2*a*(w+s*wd)*P)+2*a*s*w*Pd
    return K,G,Ki,Kd,Gd

def modes(s):
    K,G,*_=coefficients(s,0);return np.sqrt(np.diag(G)/np.diag(K))

def profile(t,A,B):
    h=(1-np.cos(np.pi*t/ramp_time))/2;hd=np.pi/(2*ramp_time)*np.sin(np.pi*t/ramp_time)
    return tuple((1-h)*x+h*y for x,y in zip(A,B)),tuple(hd*(y-x) for x,y in zip(A,B))

def mat_ramp(A,B,tol):
    if A==B:return hold(*A,ramp_time)
    def fun(t,z):
        (s,th),_=profile(t,A,B);_,G,Ki,*_=coefficients(s,th);z=z.reshape(4,4)
        return np.vstack((Ki@z[2:],-k*k*G@z[:2])).ravel()
    sol=solve_ivp(fun,(0,ramp_time),np.eye(4).ravel(),method='DOP853',rtol=tol,atol=tol*.05)
    assert sol.success
    return sol.y[:,-1].reshape(4,4)

def hold(s,th,T):
    K,G,*_=coefficients(s,0);K=np.diag(K);G=np.diag(G);w=k*np.sqrt(G/K)
    c=np.diag(np.cos(w*T)); b=np.diag(np.sin(w*T)/(K*w));d=np.diag(-np.sin(w*T)*K*w)
    n=np.array([np.cos(th),np.sin(th)]);R=np.column_stack((n,[-n[1],n[0]]));Z=np.zeros((2,2));R4=np.block([[R,Z],[Z,R]])
    return R4@np.block([[c,b],[d,c]])@R4.T

def energy(y,s,th):
    K,G,Ki,*_=coefficients(s,th);q,p=y[:2],y[2:4]
    return float(np.real(np.vdot(p,Ki@p)+k*k*np.vdot(q,G@q))/2)

def end_energy(y,s):
    K,G,Ki,*_=coefficients(s,0);return (.5*(abs(y[2:4])**2*np.diag(Ki)+k*k*abs(y[:2])**2*np.diag(G))).tolist()

K,G,*_=coefficients(start,0);w=k*modes(start)[0];q=1/(k*np.sqrt(G[0,0]));y0=np.array([q,0,-1j*w*K[0,0]*q,0],complex)
assert abs(energy(y0,start,0)-1)<1e-12

def setup(s,th,tol):
    A=(start,0.);B=(s,0.);C=(s,th);D=(s,0.);E=(finish,0.)
    R=[mat_ramp(x,y,tol) for x,y in ((A,B),(B,C),(C,D),(D,E))]
    return R[1]@R[0]@y0,R[3]@R[2],(A,B,C,D,E)

def measure(y):
    e=end_energy(y,finish);return dict(E_phi=e[0],E_chi=e[1],E_total=sum(e),fraction_chi=e[1]/sum(e))

def scan(s,th,tol=2e-10):
    pre,post,_=setup(s,th,tol);dv=np.diff(modes(s))[0];tau=1/(2*abs(dv)) if abs(dv)>1e-12 else 333.
    times=np.linspace(0,2*tau,401);rows=[]
    for T in times:
        y=post@hold(s,th,T)@pre;r=measure(y);r['hold_time']=float(T);rows.append(r)
    best=max(rows,key=lambda r:r['fraction_chi']);first=next((r for r in rows if r['fraction_chi']>=.99),None)
    return dict(S=s,angle_degrees=math.degrees(th),delta_v=dv,half_beat_time=tau,best=best,first_99=first,curve=rows)

def audit(s,th,T,tol):
    y=y0.copy();work=0.;hist=[dict(stage='initial',E=energy(y,start,0))]
    _,_,(A,B,C,D,E)=setup(s,th,tol)
    def integrate(A,B,y):
        def fun(t,z):
            (s,th),(sd,td)=profile(t,A,B);K,G,Ki,Kd,Gd=coefficients(s,th,sd,td);q,p=z[:2],z[2:4];v=Ki@p
            power=.5*np.real(-np.vdot(v,Kd@v)+k*k*np.vdot(q,Gd@q))
            return np.r_[v,-k*k*G@q,power]
        sol=solve_ivp(fun,(0,ramp_time),np.r_[y,0j],method='DOP853',rtol=tol,atol=tol*.05);assert sol.success
        return sol.y[:4,-1],float(sol.y[4,-1].real)
    for i,(U,V) in enumerate(((A,B),(B,C),(C,D),(D,E))):
        if i==2:
            e0=energy(y,*C);y=hold(*C,T)@y;hist.append(dict(stage='hold',E=energy(y,*C),energy_drift=energy(y,*C)-e0))
        y,W=integrate(U,V,y);work+=W;hist.append(dict(stage='ramp_'+str(i+1),E=energy(y,*V),work=W))
    result=measure(y);result.update(work=work,balance_residual=result['E_total']-1-work,stage_history=hist);return result

def main():
    rng=np.random.default_rng(14001);err=0.;root_err=0.
    for s,th in [(rng.uniform(0,1),rng.uniform(-np.pi,np.pi)) for _ in range(64)]+[(r,th) for r in (.25,.875) for th in (0.,.2,.7,1.4)]:
        bg=np.zeros((2,4));bg[:,0]=np.sqrt(s)*np.array([np.cos(th),np.sin(th)]);H=hess(bg,m);K,B,G=direction_blocks(H,np.array([1.,0,0]));K2,G2,*_=coefficients(s,th)
        err=max(err,np.max(abs(K-K2)),np.max(abs(G-G2)),np.max(abs(B)))
        if s in (.25,.875):root_err=max(root_err,np.max(abs(K-G)),np.max(abs(K-np.eye(2)*K[0,0])))
    assert err<1e-10 and root_err<1e-10
    # Isotropic control (rotation at exact return), fixed orientation control, and finite grammar.
    mid=scan(9/16,np.pi/4);fixed=scan(9/16,0.);root=scan(1/4,np.pi/4)
    angles=[scan(9/16,theta) for theta in (np.pi/12,np.pi/8,np.pi/6)]
    scans=[mid]+[scan(s,np.pi/4) for s in (3/8,7/16,1/2,5/8,11/16,3/4,13/16)]
    eligible=[r for r in scans if r['first_99'] is not None];chosen=min(eligible,key=lambda r:r['first_99']['hold_time']);T=chosen['best']['hold_time'];s=chosen['S'];th=np.pi/4
    a1=audit(s,th,T,2e-10);a2=audit(s,th,T,2e-12)
    ac=audit(9/16,0.,mid['best']['hold_time'],2e-12);ar=audit(1/4,np.pi/4,333.,2e-12)
    assert abs(a2['balance_residual'])<1e-6 and abs(a1['fraction_chi']-a2['fraction_chi'])<1e-6
    assert ac['fraction_chi']<1e-16 and ar['fraction_chi']<1e-16
    out=dict(model='GENESIS 0.13 selected',status='DRIVEN_LINEAR_FOURIER_TEST',S_initial=start,S_final=finish,k=k,ramp_time=ramp_time,model_checks=72,hessian_max_error=float(err),root_isotropy_max_error=float(root_err),mid=mid,fixed=fixed,rotation_at_root=root,angles=angles,scans=scans,chosen=dict(S=s,hold_time=T,angle_degrees=45,first_99=chosen['first_99'],audit=a2,coarse_audit=a1),controls=dict(fixed=ac,rotation_at_root=ar))
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
