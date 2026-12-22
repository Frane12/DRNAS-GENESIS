"""Measure the missing higher moments on the original CAPTURE Galerkin trajectory."""
import argparse,csv,json,sys
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import composite_storage02 as storage
import composite_dynamic03 as dynamic
X=dynamic.X
HERE=Path(__file__).resolve().parent

def exact(out,catalog):
    rows=[]
    old=json.loads(catalog.read_text())['rows']
    assert len(old)==24
    for i,rec in enumerate(old):
        if rec['kind']=='FULL_NS_INITIAL_JET':
            u={k:X.scale(F(rec['amplitude']),v) for k,v in X.family(F(rec['d'])).items()}
            nu=F(rec['nu'])
        else:
            u={(0,s*k,0):(F(s*F(rec[label]),2),F(0),F(0)) for k,label in ((1,'low'),(2,'high')) if F(rec[label]) for s in (-1,1)}
            nu=F(1,10)
        n=X.bilinear(u,u); z=storage.moments(u,n,nu,X)
        assert all(F(rec[k])==z[v] for k,v in [('H','H'),('Ltau','Lt'),('Wtau','Wt')])
        w2=z['a']; V=z['V']; moment_weight=lambda q:(q-w2)**2-V
        j=sum(2*moment_weight(X.dot(k,k))*X.dot(k,k)*X.dot(v,n.get(k,X.zero)) for k,v in u.items())/z['M'][0]
        direct=sum(2*moment_weight(X.dot(k,k))*X.dot(k,k)*X.dot(v,X.add(n,{p:X.scale(nu,y) for p,y in X.lap(u).items()}).get(k,X.zero)) for k,v in u.items())/z['M'][0]
        assert j==z['Vnl'] and direct==j+z['Vvisc']
        neg={k:X.scale(-1,v) for k,v in u.items()}
        sign=storage.moments(neg,X.bilinear(neg,neg),nu,X)
        assert z['M']==sign['M'] and all(a==-b for a,b in zip(z['N'],sign['N']))
        adv=rec['kind']=='FULL_NS_INITIAL_JET' and F(rec['H'])>=0 and F(rec['residuals']['4,4'])>0
        rows.append(dict(index=i,kind=rec['kind'],prior_adverse=adv,M=list(map(str,z['M'])),N=list(map(str,z['N'])),
                         C3=str(z['c3']),V=str(V),Vdot_nl=str(j),Vdot_visc=str(z['Vvisc']),Vdot=str(direct)))
    assert sum(r['prior_adverse'] for r in rows)==13
    # Positive squared vorticity masses on four transverse shear modes.
    qs=(1,4,9,16)
    null=[1/np.prod([F(x-y) for y in qs if x!=y],dtype=object) for x in qs]
    assert all(sum(vec*q**k for vec,q in zip(null,qs))==0 for k in range(3))
    assert sum(vec*q**3 for vec,q in zip(null,qs))==1
    mass=[[1+sg*e for e in null] for sg in (-1,1)]
    assert min(min(v) for v in mass)>0
    ms=[[sum(m*q**j for m,q in zip(v,qs)) for j in range(4)] for v in mass]
    assert ms[0][:3]==ms[1][:3] and ms[0][3]!=ms[1][3]
    scales=[dict(lam=str(s**j),M3=str(s**(7*j)),N2=str(s**(7*j)),Vdot=str(s**(6*j)),Wtau=str(s**(3*j))) for s in (F(6,5),F(2),F(4)) for j in range(12)]
    storage.emit(out/'moment-exact.json',dict(scope='FINITE_T3_EXACT_JETS_AND_R3_SCALING_ONLY',rows=rows,shear_same_low_moments=[list(map(str,v)) for v in ms],DSS=scales))

def measure(row,ah,u,w,sw,k,mask,q,nu,split):
    fft=lambda a:np.fft.fftn(a,axes=(-3,-2,-1),norm='forward')
    cross=lambda a,b:np.cross(a,b,axisa=0,axisb=0,axisc=0)
    wh=1j*cross(k,ah)
    # curl kills the Leray longitudinal term after the identical retained mask.
    wn=1j*cross(k,fft(cross(u,w))*mask)
    mass=np.sum(abs(wh)**2,axis=0); trans=2*np.real(np.sum(np.conj(wh)*wn,axis=0))
    M=[float(np.sum(q**j*mass)) for j in range(4)]
    N=[float(np.sum(q**j*trans)) for j in range(3)]
    m0=M[0]; a=M[1]/m0; b=M[2]/m0
    V=float(np.sum((q-a)**2*mass)/m0); C3=float(np.sum((q-a)**3*mass)/m0)
    centered=((q-a)**2-V)
    j=float(np.sum(centered*trans)/m0)
    sum_j=(N[2]-2*a*N[1]+(2*a*a-b)*N[0])/m0
    visc=-2*nu*C3; dM=[N[j]-2*nu*M[j+1] for j in range(3)]
    direct=(dM[2]-2*a*dM[1]+(2*a*a-b)*dM[0])/m0
    err=lambda x,y:abs(x-y)/(1+abs(x)+abs(y))
    assert max(err(j,sum_j),err(j+visc,direct),err(N[0],2*row['P']),err(N[1]*nu,row['Ddot_nl']),err(V,row['Q_variance']))<5e-8
    Z=row['Z']; Q=(row['P']-row['D'])/Z**2; W=nu**2*V/Z**2
    selected=dict(t=row['t'],tau=row['tau'],E=row['E'],Z=Z,Q=Q,L=row['D']/Z**2,
                  **{f'M{j}':v for j,v in enumerate(M)},**{f'N{j}':v for j,v in enumerate(N)},V=V,C3=C3,Vdot_nl=j,Vdot_visc=visc,Vdot=j+visc,
                  W=W,Wtau=nu**2*(j+visc)/Z**3-2*Q*W,pressure_iso=2*row['U_pressure_iso'],pressure_aniso=2*row['U_pressure_aniso'],
                  Pdot_projection_residual=row['projected_Pdot_residual'],Ddot_split_residual=row['Ddot_split_error'])
    modes=np.max(abs(k),axis=0); tail=modes>=.7*max(modes[mask])
    selected['M3_tail_fraction']=float(np.sum((q**3*mass)[tail])/M[3])
    selected['N2_tail_abs_fraction']=float(np.sum(abs((q**2*trans)[tail]))/max(np.sum(abs(q**2*trans)),1e-300))
    for lo,hi in ((0,2),(2,4),(4,8),(8,np.inf)):
        idx=(q>=lo**2)&(q<hi**2)
        selected[f'N2_shell{lo}']=float(np.sum((q**2*trans)[idx]))
        selected[f'Vnl_shell{lo}']=float(np.sum((centered*trans)[idx])/m0)
    assert err(sum(selected[f'N2_shell{lo}'] for lo in (0,2,4,8)),N[2])<5e-8
    assert err(sum(selected[f'Vnl_shell{lo}'] for lo in (0,2,4,8)),j)<5e-8
    selected.update(zip(('N2_stretch','N2_transport','Vnl_stretch','Vnl_transport'),('','','','')))
    if split:
        ws=fft(sw)*mask
        wt=wn-ws
        def pairing(v,weight):return float(2*np.real(np.sum(weight*np.conj(wh)*v)))
        # Independent transport check, not inferred only from the difference.
        gradw=np.fft.ifftn(1j*wh[:,None]*k[None],axes=(-3,-2,-1),norm='forward').real
        tr=-fft(np.einsum('j...,ij...->i...',u,gradw))*mask
        assert np.max(abs(tr-wt))/(1+np.max(abs(wn)))<1e-8
        selected.update(N2_stretch=pairing(ws,q*q),N2_transport=pairing(wt,q*q),
                        Vnl_stretch=pairing(ws,centered)/m0,Vnl_transport=pairing(wt,centered)/m0)
    return selected

def dns(out,spec):
    import capture_run as cap
    import scale_budget
    orig=scale_budget.ScaleCapture; rows=[]
    stride=max(1,spec['steps']//40)
    class Observer(orig):
        def observe(self,row,ah,u,w,sw,lap,k,mask,q,dt,visc):
            super().observe(row,ah,u,w,sw,lap,k,mask,q,dt,visc)
            rows.append(measure(row,ah,u,w,sw,k,mask,q,visc,len(rows)%stride==0))
    scale_budget.ScaleCapture=Observer
    try:quality=cap.compute(out/'trajectory',spec)
    finally:scale_budget.ScaleCapture=orig
    with (out/'moments.csv').open('w',newline='') as f:
        csvw=csv.DictWriter(f,fieldnames=list(rows[0]));csvw.writeheader();csvw.writerows(rows)
    A=lambda key:np.array([r[key] for r in rows])
    t=A('t'); V=A('V'); vd=A('Vdot'); tau=A('tau'); W=A('W')
    fd=np.gradient(V,t,edge_order=2); fd_w=np.gradient(W,tau,edge_order=2)
    de=lambda x,y:float(np.max(abs(x[1:-1]-y[1:-1])/(1+abs(x[1:-1])+abs(y[1:-1]))))
    j=dynamic.feedback.positive_clock_j(A('Q'),tau)
    storage.emit(out/'moment-summary.json',dict(scope='SAMPLED_DEALIASED_T3_NOT_CERTIFIED',spec=spec,quality=quality,
        samples=len(rows),separate_transport_checks=sum(bool(r['N2_stretch']!='') for r in rows),
        max_M3_tail_fraction=float(max(A('M3_tail_fraction'))),max_N2_tail_abs_fraction=float(max(A('N2_tail_abs_fraction'))),
        fraction_visc_V_grows=float(np.mean(A('Vdot_visc')>0)),
        Vdot_fd_max_relative=de(vd,fd),Wtau_fd_max_relative=de(A('Wtau'),fd_w),J_plus=float(j[-1])))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=Path);g=p.add_mutually_exclusive_group(required=True);g.add_argument('--spec');g.add_argument('--catalog',type=Path)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
    if a.catalog:exact(a.out,a.catalog)
    else:dns(a.out,json.loads(a.spec))
