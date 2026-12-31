"""Dealiased periodic pressure history. Each run starts from theta's coefficients."""
import sys
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicHermiteSpline, CubicSpline
from scipy.optimize import brentq
import json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'theta'))
from evolve import Box, initial, cases, nu, end, cross, dot

def proj(b,h):
    return h-np.array([k*b.invL*dot(b.w,h) for k in b.w])

def adv(b,U,h):
    return b.ft(sum(v*b.inv(1j*k*h) for k,v in zip(b.w,U)))

def rhs(b,X,checks=False):
    u,w=X
    U=b.inv(u)
    rot=b.ft(cross(U,b.inv(1j*cross(b.w,u))))
    grad=b.ft(np.array([.5*dot(U,U)]))[0]
    c=np.array([1j*k*grad for k in b.w])-rot
    F=proj(b,rot)
    F[:,b.depth,b.m,0]=0
    g=c+F
    h=adv(b,U,w)
    d=np.stack([F,g-h])-nu*b.L*X
    if not checks:return d
    norm=lambda v: np.sqrt(np.sum(b.mult*dot(v.conj(),v).real))
    res=d[0]+adv(b,U,u)-g+nu*b.L*u
    passive=d[0]-d[1]+adv(b,U,u-w)+nu*b.L*(u-w)
    return d,[norm(g),norm(res),norm(passive),norm(proj(b,g)),norm(d[0]-b.rhs(u))]

def work(b,u,w,u0,t,j):
    mask=b.L>2**(.8*j)
    v=mask*u
    p=mask*proj(b,w)
    z=v-p
    f=mask*(u-u0*np.exp(-nu*b.L*t))
    def ip(a,c):return np.sum(b.mult*dot(a.conj(),c).real)
    def cost(a):return ip(b.L*a,b.N(a))
    def diss(a):return nu*ip(b.L*a,b.L*a)
    # Symmetric polarization, coefficient of x in P(f+xp) divided by 3
    P,H,O=map(cost,(v,p,z))
    mix=(cost(f+p)-cost(f-p)-2*H)/6
    return [P,H,O,P-H-O,mix,diss(v),diss(p),diss(f)]

def run(name):
    k,m,z,h=cases['B' if name=='shift' else name]
    b=Box(k,m,nu,.37 if name=='shift' else 0,depth=z)
    u0=initial(Box(k,m,nu,depth=z))
    X=np.stack([u0,np.zeros_like(u0)])
    rows=[]
    for i in range(round(end/h)+1):
        if i%2==0:
            a,r=rhs(b,X,True)
            u,w=X
            wt=b.mult*b.L*dot(u.conj(),u).real
            row=[i*h,.5*wt.sum(),np.sum(b.mult*b.L*dot(u.conj(),a[0]).real),*r]
            row.extend([wt[b.tail].sum()/wt.sum()])
            for j in range(3):row.extend(work(b,u,w,u0,i*h,j))
            rows.append(row)
        else:a=rhs(b,X)
        if i<round(end/h):
            q=rhs(b,X+h*a/2)
            v=rhs(b,X+h*q/2)
            d=rhs(b,X+h*v)
            X+=h/6*(a+2*q+2*v+d)
    cols='t Z Y g res passive longitudinal rhs tail'.split()
    terms='P PPP old cross PFF D Dp Df'.split()
    cols.extend(f'{key}{j}' for j in range(3) for key in terms)
    vals=np.array(rows)
    assert np.isfinite(vals).all()
    np.savetxt(here/(name+'.csv'),vals,delimiter=',',header=','.join(cols),comments='')
    ref=np.genfromtxt(here.parent/'theta'/(('B' if name=='shift' else name)+'.csv'),names=True,delimiter=',')
    out=dict(k=[k,m,z],dt=h,shape=list(b.shape),shift=.37 if name=='shift' else 0,
        max_error_theta_Z=max(abs(vals[:,1]-ref['Z'])),max_error_theta_Y=max(abs(vals[:,2]-ref['Y'])),
        max_theta_full_NS_residual=max(ref['residual']),max_theta_pressure_truncation=max(abs(vals[:,3]-ref['gradp'])),
        maxima=dict(zip(cols[3:9],np.max(vals[:,3:9],axis=0))),records=[])
    t,Z,Y=vals[:,:3].T
    zz=CubicHermiteSpline(t,Z,Y)
    start=0.
    for j in range(3):
        R=Z[0]*2**j
        hits=np.flatnonzero(Z>=2*R)
        if not hits.size:break
        i=hits[0]
        stop=brentq(lambda s:zz(s)-2*R,t[i-1],t[i])
        cyc=vals[:,9+8*j:17+8*j]
        def integ(a):return CubicSpline(t,a).integrate(start,stop)/R
        data=dict(zip(terms,integ(cyc)))
        data.update(j=j,start=start,end=stop,Y=integ(Y),other=integ(Y-cyc[:,0]+cyc[:,5]),
            half_test="PASS" if data['PPP']>=.5*data['P'] else "FAIL")
        out['records'].append(data)
        start=stop
    (here/(name+'.json')).write_text(json.dumps(out,indent=2)+'\n')
    print(name,len(out['records']),out['max_error_theta_Z'],flush=True)

if __name__=='__main__':
    for name in sys.argv[1:] or [*cases,'shift']:run(name)
