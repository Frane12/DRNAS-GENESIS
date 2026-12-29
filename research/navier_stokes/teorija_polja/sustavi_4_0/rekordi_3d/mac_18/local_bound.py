"""Local enclosure for the continuous-time MAC ODE starting at P u_record.

The inequalities are analytic. All reported evaluations use FP64 without interval
rounding. The result excludes time stepping error and continuum discretization error.
"""
import csv
import hashlib
import io
import json
from pathlib import Path
import sys
import zipfile

import numpy as np


def probe(path):
    with zipfile.ZipFile(path) as a:
        def table(name):
            return list(csv.DictReader(io.TextIOWrapper(a.open("lab/" + name + ".csv"))))
        rec = table("record_fields")
        log = table("feedback")
        cfg = dict(s.split("=", 1) for s in a.read("lab/transit.txt").decode().splitlines() if "=" in s)
        nu = float(cfg["nu_fp32"])
        n = round((int(rec[0]["bytes"]) / 16)**(1/3))
        h = 2*np.pi/n
        g = np.rint(np.fft.fftfreq(n)*n)
        z,y,x = np.meshgrid(g,g,np.arange(n//2+1), indexing="ij", sparse=True)
        D = [(1-np.exp(-1j*h*q))/h for q in (x,y,z)]
        L = sum(abs(d)**2 for d in D)
        axes = (-3,-2,-1)

        def project(v):
            out = np.fft.rfftn(v,axes=axes)
            p = sum(d*w for d,w in zip(D,out))/np.where(L>0,L,1)
            for i,d in enumerate(D):
                out[i] -= d.conj()*p
            return np.fft.irfftn(out, s=(n,n,n), axes=axes)

        def lap(u):
            return sum(2*u-np.roll(u,-1,axis=j)-np.roll(u,1,axis=j) for j in axes)/h**2

        def B(u,v):
            out = np.zeros_like(v)
            for i in range(3):
                for j in range(3):
                    a = u[j]+np.roll(u[j],-1,axis=-1-i)
                    b = np.roll(v[i],-1,axis=-1-j)-v[i]
                    out[i] -= a*b+np.roll(a*b,1,axis=-1-j)
            return project(out/(4*h))

        def ip(u,v):
            return np.sum(u*v)/n**3

        def norm(v):
            return np.sqrt(ip(v,v))

        def slopes(v):
            return np.array([[np.max(abs(np.roll(w,-1,axis=j)-w))/h for j in axes] for w in v])

        def rhs(v):
            return B(v,v)-nu*lap(v)

        def one(s, horizon=None):
            k = int(s["k"])
            T = float(log[k+1]["dt"]) if horizon is None else horizon
            raw = a.read("lab/"+s["file"])
            assert hashlib.sha256(raw).hexdigest()==s["sha256"]
            initial = np.frombuffer(raw,"<f4",count=3*n**3).reshape((3,n,n,n)).astype(float)
            u = project(initial)
            f = rhs(u)
            g2 = (B(u,f)+B(f,u)-nu*lap(f))/2
            # v(t)=u+t*f+t^2*g2, with no numerical trajectory as input.
            r2 = B(u,g2)+B(g2,u)+B(f,f)-nu*lap(g2)
            r3 = B(f,g2)+B(g2,f)
            r4 = B(g2,g2)
            v = u + T*f + T**2*g2
            residual = T**2*(r2+T*r3+T**2*r4)
            np.testing.assert_allclose(rhs(v)-f-2*T*g2, residual, atol=1e-10,rtol=1e-7)
            assert abs(ip(u,B(u,u))) < 1e-10*max(1,norm(u)**3/h)
            assert abs(ip(f,B(u,f))) < 1e-10*max(1,norm(f)**2*norm(u)/h)
            K = np.linalg.norm(slopes(u)+T*slopes(f)+T**2*slopes(g2))
            eta = np.exp(K*T)*sum(T**(i+1)*norm(r)/(i+1) for i,r in enumerate([r2,r3,r4],2))
            Lu,Lf,Lg = lap(u),lap(f),lap(g2)
            z0 = ip(u,Lu)
            Y = 2*ip(Lu,f)
            Zpp = 2*(ip(f,Lf)+2*ip(Lu,g2))
            center = Y*T+Zpp*T**2/2
            tail = 2*T**3*ip(f,Lg)+T**4*ip(g2,Lg)
            np.testing.assert_allclose(center+tail,ip(v,lap(v))-z0,atol=2e-10)
            error = abs(tail)+2*norm(lap(v))*eta+(12/h**2)*eta**2
            out = dict(k=k,T=T,Z=z0,Y=Y,Zpp=Zpp,projection_L2=norm(initial-u),K=K,
                       residual_norms=list(map(norm,(r2,r3,r4))),L2_bound=eta,
                       dZ_prediction=center,dZ_error_bound=error,dZ_interval=[center-error,center+error],
                       observed_FP32=float(log[k+1]["Z"])-float(log[k]["Z"]) if horizon is None else None)
            if n<=32:
                def rk(w,dt):
                    a1=rhs(w)
                    a2=rhs(w+dt*a1/2)
                    a3=rhs(w+dt*a2/2)
                    a4=rhs(w+dt*a3)
                    return w+dt/6*(a1+2*a2+2*a3+a4)
                full=rk(u,T)
                half=rk(rk(u,T/2),T/2)
                out["rk4_step_difference"]=norm(half-full)
                out["rk4_dZ"]=ip(half,lap(half))-z0
                assert abs(out["rk4_dZ"]-center)<=error+5e-11
                assert norm(half-v)<=eta+5e-11
            return out
        return dict(file=Path(path).name, scope="MAC ODE, FP64 evaluation, no outward rounding",
                    common_T004=one(rec[0],0.004) if n==32 and nu==float(np.float32(35/5631)) else None,
                    rows=[one(s) for s in rec if s["role"] in ("initial","left","hit") and int(s["k"])+1<len(log)])


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    print(json.dumps([probe(p) for p in sys.argv[1:]],indent=2,allow_nan=False))
