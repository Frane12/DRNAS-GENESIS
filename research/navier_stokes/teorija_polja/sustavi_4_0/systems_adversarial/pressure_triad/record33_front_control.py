"""Reproducer for NEMESIS record-front audit and periodic reduced control.
Pinned inputs: main 43b0a7f5. Run from any directory with numpy/scipy installed.
The JS audit was run independently; this is the equivalent Python reproducer.
Hermite root/integral calculations are numerical, not interval certification.
"""
import json
from pathlib import Path
import numpy as np
from numpy.polynomial import Polynomial as P
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import brentq

BASE = Path(__file__).resolve().parents[1]
NU = .0008
EPS = [.01, .1, 1.]
ETA = [1e-12, 1e-10, 1e-6, .01, .1, 1.]

def H(z0,z1,y0,y1,h):
    return P([z0,h*y0,3*(z1-z0)-h*(2*y0+y1),2*(z0-z1)+h*(y0+y1)])

def roots(p,l,r):
    return sorted(float(x.real) for x in p.roots()
                  if abs(x.imag)<1e-10 and l<x.real<r)

def records(data,recs,nu,with_d=True):
    t,Z,Y=[data[k] for k in ('t','Z','Y')]
    if with_d: D,Dp=data['D'],data['Dp']
    M=Z[0]
    ans=[]; Xbar=0.
    z_spline=CubicHermiteSpline(t,Z,Y)
    for rec in recs:
        R=Z[0]*2**rec['j']; F=pos=neg=0.; near=np.zeros(len(EPS)); rate=np.zeros(len(ETA))
        fronttime=0.; minrate=float('inf'); maxrate=0.
        m=float(z_spline.integrate(rec['start'],rec['end'])); X=R*m/nu**3; Xbar=X+.5*Xbar
        if with_d:
            for i,h in enumerate(np.diff(t)):
                l=max(0,(rec['start']-t[i])/h);r=min(1,(rec['end']-t[i])/h)
                if l>=r:continue
                z=H(Z[i],Z[i+1],Y[i],Y[i+1],h);y=z.deriv()/h
                d=H(D[i],D[i+1],Dp[i],Dp[i+1],h)
                b=[l]+roots(y,l,r)+[r]
                for l,r in zip(b,b[1:]):
                    dz=z(r)-z(l)
                    if dz<=0:neg-=dz/R;continue
                    pos+=dz/R
                    if z(r)<=M:continue
                    if z(l)<M:l=brentq(lambda x:z(x)-M,l,r,xtol=1e-14)
                    F+=(z(r)-z(l))/R;M=z(r); fronttime+=(r-l)*h
                    extrema=[l,r]+roots(y.deriv(),l,r)
                    minrate=min(minrate,min(y(q)*nu**3/R**3 for q in extrema))
                    maxrate=max(maxrate,max(y(q)*nu**3/R**3 for q in extrema))
                    def frac(p):
                        b=[l]+roots(p,l,r)+[r]
                        return sum((z(b)-z(a))/R for a,b in zip(b,b[1:]) if p((a+b)/2)<=0)
                    for k,e in enumerate(EPS):near[k]+=frac(y-e*d)
                    for k,e in enumerate(ETA):rate[k]+=frac(y-e*R**3/nu**3)
        row=dict(j=rec['j'],R=float(R),m=m,X=float(X),Xbar=float(Xbar),ordinary_energy_loss=2*nu*m)
        if with_d:row.update(front=F,pos=pos,neg=neg,near=near.tolist(),lowrate=rate.tolist(),
                             fronttime=fronttime,minrate=minrate,maxrate=maxrate)
        ans.append(row)
    return ans

def archive():
    out={}
    for lane in ['A','B','C','half','shift']:
        p=BASE/'pressure_triad'
        recs=json.loads((p/(lane+'.json')).read_text())['records']
        data=np.genfromtxt(p/(lane+'.csv'),delimiter=',',names=True)
        ans=records(data,recs,NU,False)
        for row,rec in zip(ans,recs):row.update(PPP_minus_Dp=rec['PPP']-rec['Dp'],old_over_P=rec['old']/rec['P'])
        if lane in ['C','half']:
            theta=np.genfromtxt(BASE/'theta'/(lane+'.csv'),delimiter=',',names=True)
            out[lane+'_front']=records(theta,recs,NU,True)
        out[lane]=ans
    return out

def shear(N,dt):
    # u=(50e^-t sin y,0,50 Im[e^(ix) Σ a_n e^(iny)]), ν=1. Constant actual pressure.
    # The full nonlinear PDE reduces exactly to this linear Fourier ladder;
    # RK4 and |n|<=N are numerical approximations.
    n=np.arange(-N,N+1);k=1+n*n; a=np.zeros(2*N+1);a[N]=1.; rows=[]
    def rhs(t,a):
        am=np.r_[0,a[:-1]];ap=np.r_[a[1:],0]
        return -25*np.exp(-t)*(am-ap)-k*a
    for i in range(round(.2/dt)+1):
        t=i*dt;b=rhs(t,a);ex=np.exp(-2*t)
        Z=625*ex+625*np.dot(k,a*a);Y=-1250*ex+1250*np.dot(k,a*b)
        D=1250*(ex+np.dot(k*k,a*a));Dp=-2500*ex+2500*np.dot(k*k,a*b)
        rows.append((t,Z,Y,D,Dp))
        if i==round(.2/dt):break
        c=rhs(t+dt/2,a+dt*b/2);d=rhs(t+dt/2,a+dt*c/2);e=rhs(t+dt,a+dt*d)
        a=a+dt*(b+2*c+2*d+e)/6
    data={name:col for name,col in zip(['t','Z','Y','D','Dp'],np.array(rows).T)}
    i=np.where(data['Z']>=2500)[0][0];z=CubicHermiteSpline(data['t'],data['Z'],data['Y'])
    t_first=brentq(lambda t:z(t)-2500,data['t'][i-1],data['t'][i],xtol=1e-14)
    recs=[dict(j=0,start=0.,end=t_first)]
    return dict(N=N,dt=dt,t_first=t_first,peak_sampled=float(np.max(data['Z'])),final_Z=float(data['Z'][-1]),
                record=records(data,recs,1.,True)[0],p_hat=0.,chi=0.,V=0.)

if __name__=='__main__':
    print(json.dumps(dict(archive=archive(),shear=[shear(16,.001),shear(24,.0005),shear(32,.00025)]),indent=2))
