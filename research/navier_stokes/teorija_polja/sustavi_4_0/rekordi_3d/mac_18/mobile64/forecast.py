"""Localize a MAC-ODE threshold hit from a single left velocity, with a defect bound.

The default 0.01 horizon is fixed for both retrospective tests. Neither the accepted
right field nor its time nor the true step size enters the predictor. All numbers
are FP64 estimates, not outward-rounded intervals.
"""
import csv
import hashlib
import io
import json
from pathlib import Path
import sys
import zipfile

import numpy as np


class MAC:
    def __init__(self,n,nu):
        self.h=2*np.pi/n
        self.nu=nu
        k=np.rint(n*np.fft.fftfreq(n))
        z,y,x=np.meshgrid(k,k,np.arange(n//2+1),indexing="ij",sparse=True)
        self.D=[(1-np.exp(-1j*self.h*q))/self.h for q in (x,y,z)]
        self.L=sum(abs(q)**2 for q in self.D)
        self.axes=(-3,-2,-1)
        self.n=n

    def project(self,u):
        w=np.fft.rfftn(u,axes=self.axes)
        div=sum(d*v for d,v in zip(self.D,w))
        p=-div/np.where(self.L>0,self.L,1.)
        for i,d in enumerate(self.D):
            w[i]+=d.conj()*p
        return np.fft.irfftn(w,s=(self.n,)*3,axes=self.axes)

    def Lh(self,u):
        return sum(2*u-np.roll(u,1,j)-np.roll(u,-1,j) for j in self.axes)/self.h**2

    def advect(self,b,c):
        # Conservative flux form, equivalent to directional form on div-free b.
        out=np.zeros_like(c)
        for i in range(3):
            for j in range(3):
                face=b[j]+np.roll(b[j],-1,-1-i)
                flux=face*(c[i]+np.roll(c[i],-1,-1-j))
                out[i]-=flux-np.roll(flux,1,-1-j)
        return self.project(out/(4*self.h))

    def rhs(self,u):
        return self.advect(u,u)-self.nu*self.Lh(u)

    def S(self,u):
        return np.array([[np.max(abs(v-np.roll(v,-1,j)))/self.h for j in self.axes] for v in u])

    def rk4(self,u,t,n):
        v=u.copy()
        dt=t/n
        for _ in range(n):
            a=self.rhs(v)
            b=self.rhs(v+dt/2*a)
            c=self.rhs(v+dt/2*b)
            d=self.rhs(v+dt*c)
            v+=dt/6*(a+2*(b+c)+d)
        return v


def ip(u,v):
    return float((u*v).sum()/u[0].size)


def norm(u):
    return np.sqrt(ip(u,u))


def predict(grid,left,target,T=0.01):
    L,B,nu=grid.Lh,grid.advect,grid.nu
    u=grid.project(left)
    f=grid.rhs(u)
    g=(B(f,u)+B(u,f)-nu*L(f))/2
    Lu,Lf,Lg=map(L,(u,f,g))
    z0=ip(u,Lu)
    y=2*ip(Lu,f)
    zpp=2*ip(f,Lf)+4*ip(Lu,g)
    if not (z0<target and min(y,y+T*zpp)>0):
        return dict(status="inconclusive")
    r=[B(u,g)+B(g,u)+B(f,f)-nu*Lg,B(f,g)+B(g,f),B(g,g)]
    np.testing.assert_allclose(grid.rhs(u+T*f+T*T*g)-f-2*T*g,
                               sum(T**i*a for i,a in enumerate(r,2)),atol=2e-11)
    S=np.array([grid.S(v) for v in (u,f,g)])
    ln=[norm(v) for v in (Lu,Lf,Lg)]
    rn=list(map(norm,r))
    def error(t):
        k=np.linalg.norm(S[0]+t*S[1]+t*t*S[2])
        eta=np.exp(t*k)*sum(t**(i+1)*v/(i+1) for i,v in enumerate(rn,2))
        tail=2*t**3*abs(ipfg)+t**4*abs(ipgg)
        return tail+2*(ln[0]+t*ln[1]+t*t*ln[2])*eta+12*eta**2/grid.h**2

    ipfg,ipgg=ip(f,Lg),ip(g,Lg)
    def gap(t):
        return z0-target+y*t+0.5*zpp*t*t
    # The upper envelope is increasing. For the other endpoint we need
    # only a positive lower bound at a particular time, not monotonicity.
    if gap(T)-error(T)<=0:
        return dict(status="inconclusive")

    def interval(sign):
        a,b=0.,T
        for _ in range(44):
            t=(a+b)/2
            if gap(t)+sign*error(t)>0:
                b=t
            else:
                a=t
        return a,b

    lo=interval(1)[0]
    hi=interval(-1)[1]
    center=interval(0)[0]
    assert 0<lo<=center<=hi<=T
    assert gap(lo)+error(lo)<=0 and gap(hi)-error(hi)>0
    return dict(status="local_MAC_FP64",Z=z0,Y=y,Zpp=zpp,horizon=T,target=target,
                delay=[lo,hi],quadratic_delay=center,width=hi-lo,
                error_at_upper=error(hi),projection_L2=norm(u-left))


def check(grid,left,forecast):
    # Independent integration, checked only after freezing both endpoints.
    u=grid.project(left)
    def Z(w):
        return ip(w,grid.Lh(w))
    lo,hi=forecast["delay"]
    zlo,zhi=[Z(grid.rk4(u,t,2))-forecast["target"] for t in (lo,hi)]
    assert zlo<0<zhi
    frac=-zlo/(zhi-zlo)
    t=lo+(hi-lo)*frac
    w1,w2=grid.rk4(u,t,1),grid.rk4(u,t,2)
    return dict(rk4_endpoint_gaps=[zlo,zhi],rk4_secant_delay=t,
                rk4_secant_gap=Z(w2)-forecast["target"],rk4_refinement_L2=norm(w1-w2))


def forecast_events(path, horizon=0.01):
    with zipfile.ZipFile(path) as a:
        cfg=dict(s.split("=",1) for s in a.read("lab/transit.txt").decode().splitlines() if "=" in s)
        rows=list(csv.DictReader(io.TextIOWrapper(a.open("lab/record_fields.csv"))))
        n=round((int(rows[0]["bytes"])/16)**(1/3))
        assert rows[0]["role"]=="initial" and n in (32,64,96) and cfg["format"]=="MAC18"
        grid=MAC(n,float(cfg["nu_fp32"]))
        out=[]
        for row in rows:
            if row["role"]!="left":
                continue
            raw=a.read("lab/"+row["file"])
            assert hashlib.sha256(raw).hexdigest()==row["sha256"]
            left=np.frombuffer(raw,"<f4").reshape(3,n,n,n).astype(float)
            lev=int(row["level"])
            start=float(row["t"])
            p=predict(grid,left,2**lev*float(rows[0]["Z"]),T=horizon)
            if "delay" in p:
                p.update(check(grid,left,p))
                p["time"]=[start+t for t in p["delay"]]
                p["rk4_time"]=start+p["rk4_secant_delay"]
            out.append(dict(level=lev,k=int(row["k"]),start=start,**p))
        # Compare with the recorded interpolation, which uses both sides.
        observed=list(csv.DictReader(io.TextIOWrapper(a.open("lab/crossings.csv"))))
        for p,row in zip(out,observed,strict=True):
            p["linear_from_log"]=float(row["t_linear"])
            # Compare a line through matched FP64 endpoints, isolating the
            # interpolation error from the log normalization and FP32 solver.
            left_row=next(r for r in rows if int(r["k"])==p["k"] and r["role"]=="left")
            raw=a.read("lab/"+left_row["file"])
            left=np.frombuffer(raw,"<f4").reshape(3,n,n,n).astype(float)
            dur=float(row["t_hi"])-float(row["t_lo"])
            u=grid.project(left)
            w=grid.rk4(u,dur,2)
            z=ip(u,grid.Lh(u))
            zw=ip(w,grid.Lh(w))
            p["linear_matched"]=p["start"]+dur*(float(row["target_Z"])-z)/(zw-z)
            if "time" in p:
                p["linear_inside"]=bool(p["time"][0]<=p["linear_from_log"]<=p["time"][1])
        return dict(file=Path(path).name,results=out)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    print(json.dumps(forecast_events(sys.argv[1]),indent=2,allow_nan=False))

