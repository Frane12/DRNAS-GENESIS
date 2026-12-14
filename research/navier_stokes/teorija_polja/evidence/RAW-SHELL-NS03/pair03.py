"""Direct unforced 3D Galerkin test of simultaneous, rather than separate, peaks."""
from pathlib import Path
import sys, argparse, json
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'RAW-SHELL-NS01'))
from shell01 import Grid,check,dump

def seed(g,case):
    p=4 if case=='overlap' else 7
    v=np.zeros(g.k.shape,complex)
    v[0,0,3,2]=.06
    v[1,p,0,0]=-1j
    v[1,-p,0,0]=1j
    if case=='original':
        v[1,p,0,0]=-.5j
        v[1,-p,0,0]=.5j
        v[2,5,5,0]=v[2,-5,-5,0]=1.
        check(g.shell(v,v).sum()/2,1.2536)
        return v
    # Positive ky with zero kz needs an explicit conjugate.
    for s,q,b in ([(3,2,12/13),(0,7,5/13)] if case=='reverse' else [(1,7,1.)]):
        v[2,s,q,0]=b/2
        v[2,-s,-q,0]=b/2
    assert np.max(abs(v-g.proj(v)))<1e-12
    assert np.max(abs(v[:,g.x>=64]))==0
    check(g.shell(v,v).sum()/2,1.2536)
    return v

def diag(E,T,nu,k):
    x=np.arange(len(E),dtype=float)
    U,W,H=[np.clip((x/d**2-1)/3,0.,1.) for d in (k/2,k,2*k)]
    B,A,C=(float(E@z) for z in (U,W,H))
    floor=nu**2/(16*k)
    M=B+floor
    r=A/M
    s=C/(A+floor/2)
    w=A/(A+floor/2)
    d=s*(1-w)
    P=r*s
    V=w*H+d*W-P*U
    power=T-2*nu*x*E
    dr=float((W-r*U)@power)/M
    ds=float((H-s*W)@power)/(A+floor/2)
    dp=dr*s+ds*r
    if P==0:root=1.
    elif P<=d:root=1+3*P/d
    else:root=4+12*(P-d)/w
    assert 1.-1e-12<=root<=16.+1e-12
    weight=(x-k*k*root)*V
    assert weight.min()>=-1e-9
    J=float(V@T)
    gap=2*nu*float(weight@E)/M
    damping=2*nu*k*k*root*P*(floor/M+1-w)
    defect=check(dp,J/M-gap-damping,1e-9)
    check(float(E@V),P*(floor+(1-w)*M))
    check(2*k*C/nu**2,4*P*((k/2)*B/nu**2)+(2*P+s)/16)
    return dict(k=k,B=B,A=A,C=C,r=r,s=s,P=P,dr=dr,ds=ds,dp=dp,
                J=float(W@T),visc=2*nu*float((x*W)@E),J_hi=float(H@T),visc_hi=2*nu*float((x*H)@E),
                gain=J/M,gap=gap,damping=damping,defect=defect,
                dA=float(W@power),dC=float(H@power))

def stats(rs):
    t=np.array([v['t'] for v in rs])
    def a(key):return np.array([v[key] for v in rs])
    def peak(key):
        v=a(key);i=int(v.argmax())
        return dict(value=float(v[i]),t=float(t[i]),boundary=i in (0,len(v)-1))
    out={key:peak(key) for key in ('r','s','P','A','C')}
    denom=out['r']['value']*out['s']['value']
    out.update(k=rs[0]['k'],overlap=out['P']['value']/denom if denom else None,
               max_defect=max(a('defect').tolist()),P_end=float(a('P')[-1]),
               max_product_balance_error=float(np.max(abs(np.diff(a('P'))-np.diff(t)*(a('dp')[:-1]+a('dp')[1:])/2))))
    return out

def direction(g,v,t,nu):
    """Split Frobenius norm of strain by input direction. No inference of flux along a line."""
    u=g.inv(v)
    omega=g.inv(1j*np.cross(g.k,v,axis=0))
    def tangent(a):
        l=np.sqrt(np.sum(a*a,axis=0))
        ok=l>1e-12*l.max()
        return np.divide(a,l,out=np.zeros_like(a),where=ok),ok
    a,ua=tangent(u)
    b,ub=tangent(omega)
    S=np.empty((3,3)+u.shape[1:],dtype=float)
    for i in range(3):
        for j in range(i+1):
            S[i,j]=S[j,i]=g.inv(.5j*(g.k[i]*v[j]+g.k[j]*v[i]))
    ss=np.einsum('ij...,ij...->...',S,S)
    total=ss.sum()
    def fraction(n,ok):
        sn=np.einsum('ij...,j...->i...',S,n)
        fraction=float(np.einsum('ij,ij->',sn.reshape(3,-1),sn.reshape(3,-1))/total)
        assert 0<=fraction<=2/3+1e-10
        return dict(along=fraction,undefined=float(ss[~ok].sum()/total))
    check(2*float(ss.mean()),float(g.shell(v,g.x*v).sum()))
    return dict(t=t,diss=2*nu*float(ss.mean()),velocity=fraction(a,ua),vorticity=fraction(b,ub))

def run(case,n,steps,end):
    g=Grid(n)
    v=seed(g,case)
    nu=.003 if case=='overlap' else .01
    dt=end/steps
    assert 0<dt<=.0100000001 and n%2==0 and n>=48
    def rhs(a):return g.nonlin(a)-nu*g.x*a
    records={8:[],16:[]}
    adv=[]
    directions=[]
    prev=1.2536
    for j in range(steps+1):
        nv=g.nonlin(v)
        E=g.shell(v,v)/2
        T=g.shell(v,nv)
        check(T.sum(),0.)
        energy=float(E.sum())
        assert energy<=prev+1e-12
        prev=energy
        if j in (0,steps//2,steps):
            err=nv-g.adv(v)
            e=float(np.sqrt(g.shell(err,err).sum()))
            check(e,0.,1e-8)
            adv.append(e)
        if j%max(1,steps//20)==0 or j==steps:directions.append(direction(g,v,j*dt,nu))
        for k,rr in records.items():
            rr.append(dict(t=j*dt,E=energy,**diag(E,T,nu,k)))
        if j%40==0:print('step',case,n,j,energy,flush=True)
        if j==steps:break
        k1=nv-nu*g.x*v
        k2=rhs(v+dt*k1/2)
        k3=rhs(v+dt*k2/2)
        k4=rhs(v+dt*k3)
        v+=dt*(k1+2*k2+2*k3+k4)/6
    assert np.max(abs(v-g.proj(v)))<1e-10
    return dict(directions=directions,case=case,n=n,dt=dt,end=end,nu=nu,steps=steps,adv=max(adv),E_end=energy,
                summary=[stats(r) for r in records.values()],series=records,global_R3='OPEN')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('case',choices=['original','reverse','overlap'])
    p.add_argument('n',type=int)
    p.add_argument('steps',type=int)
    p.add_argument('--end',type=float,default=2.)
    a=p.parse_args()
    o=run(a.case,a.n,a.steps,a.end)
    dump(f'{a.case}-{a.n}-{a.steps}.json',o)
    print('PAIRS',json.dumps(o['summary']),flush=True)
