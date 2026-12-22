"""Exact full-PDE initial jets and archive-only dynamic storage replay."""
import argparse, csv, json, math, sys
from pathlib import Path
from fractions import Fraction as F
import numpy as np
import composite_storage02 as prior
import composite_feedback01 as feedback
sys.path.insert(0,str(Path(__file__).parent/'engine'))
import exact as X

WEIGHTS=(4,4,1,1,1)
ZERO=(0,0,0)

def addk(k,l):return tuple(a+b for a,b in zip(k,l))
def conv(a,b,pair):
    out={}
    for k,v in a.items():
        for l,w in b.items():
            n=addk(k,l);x=pair(v,w);y=out.get(n)
            out[n]=x if y is None else (addk(x,y) if isinstance(x,tuple) else x+y)
    return out

def cross(a,b):return tuple(a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3))
def strain(k,v):return tuple((k[i]*v[j]+k[j]*v[i])/2 for i in range(3) for j in range(3))
def matvec(a,v):return tuple(X.dot(a[i:i+3],v) for i in (0,3,6))
def satp(p,ell):return (1+p/(ell**2+abs(p)))/2
def inv(x):return 1/(1+x)

def jet(u,nu):
    n=X.bilinear(u,u); r=X.add(n,{k:X.scale(nu,v) for k,v in X.lap(u).items()})
    rt=X.add(X.bilinear(r,u),X.bilinear(u,r),{k:X.scale(nu,v) for k,v in X.lap(r).items()})
    q=prior.moments(u,n,nu,X); z=q['z']; Q=q['Q']; L=q['L']; W=q['W']; ell=L
    omega={k:cross(k,v) for k,v in u.items()}; ot={k:cross(k,v) for k,v in r.items()}
    ss={k:strain(k,v) for k,v in u.items()}; st={k:strain(k,v) for k,v in r.items()}
    om2=conv(omega,omega,X.dot);om2t=conv(omega,ot,X.dot)
    M4=X.ip({k:(v,) for k,v in om2.items()},{k:(v,) for k,v in om2.items()},0)
    M4t=4*X.ip({k:(v,) for k,v in om2.items()},{k:(v,) for k,v in om2t.items()},0)
    a=conv(ss,omega,matvec); at=X.add(conv(st,omega,matvec),conv(ss,ot,matvec))
    stretch=X.ip(a,a,0); stretch_t=2*X.ip(a,at,0)
    B=X.ip(omega,a,0); Bt=X.ip(ot,a,0)+X.ip(omega,at,0)
    zd=X.ip(u,r); zdd=X.ip(r,r)+X.ip(u,rt)
    assert B-nu*q['M'][1]==zd==q['H']
    assert Bt-nu*2*X.ip(u,r,2)==zdd
    # Pressure Hessian from the removed longitudinal part of the unprojected RHS.
    un={}
    for k,v in u.items():
        for l,w in u.items():
            m=addk(k,l);x=X.scale(-X.dot(v,l),w)
            un[m]=addk(un.get(m,ZERO),x)
    hm={k:tuple(k[i]*(v[j]-n.get(k,ZERO)[j]) for i in range(3) for j in range(3)) for k,v in un.items()}
    assert all(v[3*i+j]==v[3*j+i] for v in hm.values() for i in range(3) for j in range(3))
    p=-X.ip(omega,conv(hm,omega,matvec),0)/z**3
    G=zdd/z**3
    C=M4/(4*z*z); Ct=M4t/(4*z**3)-2*Q*C
    den=2*z*stretch+ell**2*z**4
    dt=2*zd*stretch+2*z*stretch_t+4*ell**2*z**3*zd
    A=B*B/den; At=(2*B*Bt*den-B*B*dt)/(den*den*z)
    assert C>0 and 0<=A<=1
    # C0 and ell are frozen at initial value when differentiating.
    b=(F(1,2), inv(W/ell**2), F(1,2), A, F(1,2))
    bd=(-q['Lt']/(4*ell), -q['Wt']/ell**2*b[1]**2, -Ct/(4*C), At, -ell*(satp(p,ell)-F(1,2)))
    target=(1-b[0],1-b[1],1-b[2],A,satp(p,ell))
    v=G-2*Q*Q
    qp=v if Q>0 or (Q==0 and v>0) else F(0)
    base=qp+F(1,2)*max(Q,0)**2
    rows={}
    for name,c in [('fixed',(F(1),)*5),('ramp',(F(1,2),)*5),('initialized',target)]:
        cp=(F(0),)*5 if name=='fixed' else tuple(ell*(s-x) for x,s in zip(c,target))
        g=base+ell*sum(w*(x*d+y*v) for w,x,d,y,v in zip(WEIGHTS,c,bd,cp,b))
        rows[name]=str(g)
    return dict(H=str(zd),Q=str(Q),Q_tau=str(v),p=str(p),W=str(W),C=str(C),C_tau=str(Ct),A=str(A),A_tau=str(At),Ltau=str(q['Lt']),Wtau=str(q['Wt']),residuals=rows)

def exact(out,catalog):
    rows=[]
    for d in (F(0),F(1,2),F(1),F(2),F(4)):
        coeff=X.coefficients(d); nu=coeff['P']/coeff['X']
        for amp in (F(999,1000),F(1),F(1001,1000),F(2)):
            u={k:X.scale(amp,v) for k,v in X.family(d).items()}
            rows.append(dict(kind='FULL_NS_INITIAL_JET',d=str(d),amplitude=str(amp),nu=str(nu),**jet(u,nu)))
    for a,b in ((1,1),(4,1),(1,0),(0,1)):
        u={(0,s*k,0):(F(s*amp,2),F(0),F(0)) for k,amp in ((1,a),(2,b)) if amp for s in (-1,1)}
        row=jet(u,F(1,10));assert F(row['p'])==0 and F(row['H'])<0
        rows.append(dict(kind='EXACT_UNFORCED_SHEAR',low=a,high=b,**row))
    if catalog:
        old=json.loads(catalog.read_text())['rows']
        assert len(old)==len(rows)
        for a,b in zip(old,rows):
            assert a['kind']==b['kind'] and all(F(a[k])==F(b[k]) for k in ('H','Ltau','Wtau'))
        adverse=[i for i,a in enumerate(old) if a['kind']=='FULL_NS_INITIAL_JET' and F(a['H'])>=0 and F(a['residuals']['4,4'])>0]
    else: adverse=[]
    dss=[]
    for ratio in (F(6,5),F(2),F(4)):
        for i in range(12):
            lam=ratio**i
            assert lam**2/lam==lam
            dss.append(dict(ratio=str(ratio),cycle=i,F=str(lam),g=str(lam**2),clock=str(1/lam)))
    prior.emit(out/'dynamic-exact.json',dict(scope='EXACT_RATIONAL_T3_INITIAL_JETS_AND_R3_SCALING_ONLY',rows=rows,prior_adverse_indices=adverse,prior_adverse_still_positive={n:[i for i in adverse if F(rows[i]['residuals'][n])>0] for n in ('fixed','ramp','initialized')},DSS=dss))

def replay(out,previous,source):
    rows=feedback.read(previous/'storage.csv')
    receipt=previous/'storage-summary.json'
    provenance=json.loads(receipt.read_text()) if receipt.exists() else {}
    arr=lambda k:np.array([r[k] for r in rows],float)
    t,tau,Q,L,W,J,C,A,p=map(arr,('t','tau','Q','L','W','J_plus','flatness','alignment','pressure_G'))
    ell=L[0]; assert ell>0 and C[0]>0
    q=ell*np.diff(tau); assert min(q)>=0
    b=np.array([1/(1+L/ell),1/(1+W/ell**2),1/(1+C/C[0]),A,np.zeros(len(t))])
    s=np.array([1-b[0],1-b[1],1-b[2],A,(1+p/(ell**2+abs(p)))/2])
    a=np.full_like(b,.5);mem=np.full(len(t),.5)
    for i,x in enumerate(q):
        decay=math.exp(-x); gain=-math.expm1(-x)
        a[:,i+1]=decay*a[:,i]+gain*(s[:,i]+s[:,i+1])/2
        mem[i+1]=decay*mem[i]+gain*(s[-1,i]+s[-1,i+1])/2
    b[-1]=1-mem
    storage=ell*np.array(WEIGHTS)@(a*b); active=np.maximum(Q,0)
    Fv=active+storage; debit=Fv-Fv[0]+.5*(J-J[0])
    assert np.min(Fv)>=0 and max(storage)<=ell*sum(WEIGHTS)+1e-10
    with (out/'dynamic.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['t','tau','Jplus','Q','storage','F','debit','a1','a2','a3','a4','a5']);w.writerows(zip(t,tau,J,Q,storage,Fv,debit,*a))
    prior.emit(out/'dynamic-summary.json',dict(scope='ARCHIVE_SAMPLED_NOT_CERTIFIED',source=source,archive_receipt=provenance,J=float(J[-1]),F_max=float(max(Fv)),debit_max=float(max(debit)),positive_debit_increments=float(sum(np.maximum(np.diff(debit),0))),coefficient_motion_bound=float(ell**2*sum(WEIGHTS)*(tau[-1]-tau[0])),warning='Archived storage rows only: no M3/N2 or full variance derivative at sampled states. No new DNS.'))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);p.add_argument('--exact',action='store_true');p.add_argument('--catalog',type=Path);p.add_argument('--previous',type=Path);p.add_argument('--source',default='')
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
    if a.exact:exact(a.out,a.catalog)
    else:replay(a.out,a.previous,a.source)
