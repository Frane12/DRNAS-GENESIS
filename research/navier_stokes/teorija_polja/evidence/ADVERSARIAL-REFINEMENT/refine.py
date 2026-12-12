"""Memory-conscious full periodic NS RK4, with fixed physical shell budgets and residual lower bounds."""
import argparse, itertools, json, time, resource, hashlib
from pathlib import Path
import numpy as np
import scipy.fft as fft
import reference as ref

class Grid:
 def __init__(self,n,precision,workers):
  self.n=n; self.workers=workers; self.real=np.float64 if precision=='f64' else np.float32; self.comp=np.complex128 if precision=='f64' else np.complex64
  self.ax=np.rint(fft.fftfreq(n)*n).astype(int); self.az=np.arange(n//2+1)
  self.k=[self.ax.astype(self.real)[:,None,None],self.ax.astype(self.real)[None,:,None],self.az.astype(self.real)[None,None,:]]
  x,y,z=self.k; self.k2=x*x+y*y+z*z; self.inv2=np.divide(1,self.k2,out=np.zeros_like(self.k2),where=self.k2>0)
  self.mask=(abs(x)<n/3)&(abs(y)<n/3)&(abs(z)<n/3);self.mask[0,0,0]=False
  self.near=(abs(x)>=.8*n/3)|(abs(y)>=.8*n/3)|(abs(z)>=.8*n/3)
  self.w=np.full(n//2+1,2,dtype=self.real); self.w[0]=self.w[-1]=1
  self.diffmax=float(self.k2[self.mask].max()); self.cuts=[0,8,12,20,32,48,64,96,128,192,10000]
 def F(self,x): return fft.rfftn(x,axes=(-3,-2,-1),norm='forward',workers=self.workers)
 def inv(self,x): return fft.irfftn(x,s=(self.n,)*3,axes=(-3,-2,-1),norm='forward',workers=self.workers)
 def project(self,v,cut=True):
  x,y,z=self.k; d=x*v[0]+y*v[1]+z*v[2];d*=self.inv2
  for i in range(3):v[i]-=self.k[i]*d
  if cut:v*=self.mask
  return v
 def pad(self,v,source):
  a=np.zeros((3,*self.k2.shape),dtype=self.comp);ix=source.ax%self.n;iz=source.az
  a[:,ix[:,None,None],ix[None,:,None],iz[None,None,:]]=v
  return self.project(a)
 def sum(self,a):return float(np.sum(a*self.w,dtype=np.float64))
 def ip(self,a,b):return sum(self.sum((a[i].conj()*b[i]).real) for i in range(3))
 def amp(self,v):return abs(v[0])**2+abs(v[1])**2+abs(v[2])**2
 def physical(self,v):
  u=self.inv(v);w=np.empty_like(u)
  for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]:w[i]=self.inv(1j*(self.k[j]*v[k]-self.k[k]*v[j]))
  return u,w
 def raw(self,v,measure=False,local=False):
  u,w=self.physical(v);m={}
  if measure or local:
   u2=u[0]**2+u[1]**2+u[2]**2;m['speed_max']=float(np.sqrt(u2.max()))
   if local:
    w2=w[0]**2+w[1]**2+w[2]**2;m['omega_max']=float(np.sqrt(w2.max()))
    threshold=float(np.quantile(w2,.99));sel=w2>=threshold
    m['top1_volume']=float(sel.mean());m['top1_E_share']=float(np.sum(u2[sel],dtype=np.float64)/np.sum(u2,dtype=np.float64));m['top1_G_share']=float(np.sum(w2[sel],dtype=np.float64)/np.sum(w2,dtype=np.float64));del w2,sel
   del u2
  a=np.empty_like(v)
  for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]:a[i]=self.F(u[j]*w[k]-u[k]*w[j])
  return a,m
 def rhs(self,v,nu,measure=False):
  a,m=self.raw(v,measure);self.project(a)
  for i in range(3):a[i]-=nu*self.k2*v[i]
  return a,m
 def diag(self,v,t,nu):
  N,m=self.raw(v,local=True);self.project(N);a=self.amp(v);E=self.sum(a)/2;G=self.sum(a*self.k2);P=self.sum(a*self.k2*self.k2)
  transfer=(v[0].conj()*N[0]+v[1].conj()*N[1]+v[2].conj()*N[2]).real;I=self.sum(transfer*self.k2);shells=[]
  for lo,hi in zip(self.cuts[:-1],self.cuts[1:]):
   mask=(self.k2>=lo*lo)&(self.k2<hi*hi);es=self.sum(a*mask)/2;gs=self.sum(a*self.k2*mask);tr=self.sum(transfer*mask);shells.append(dict(lo=lo,hi=hi,E=es,G=gs,D=nu*gs,transfer=tr))
  return dict(t=t,E=E,G=G,P=P,I=I,Gdot=2*(I-nu*P),W=E*G,R=I/(nu*P),C=2*E*P/G**2,tailG_near_cut=self.sum(a*self.k2*self.near)/G,energy_nonlinear_defect=self.sum(transfer),shells=shells,**m)
 def residual(self,v):
  # 8 half-grid shifts cancel quadratic aliases in the base Fourier cube.
  # Discard all Nyquist planes; higher modes outside that cube are still missing.
  acc=np.zeros_like(v);ph=[np.exp(1j*np.pi*k/self.n).astype(self.comp) for k in self.k]
  for bits in itertools.product((0,1),repeat=3):
   z=v.copy()
   for i,b in enumerate(bits):
    if b:z*=ph[i]
   a,_=self.raw(z);del z
   for i,b in enumerate(bits):
    if b:a*=ph[i].conj()
   a*=.125;acc+=a;del a
  acc[:,self.n//2,:,:]=0;acc[:,:,self.n//2,:]=0;acc[:,:,:,-1]=0;acc[:,0,0,0]=0;self.project(acc,False)
  low=self.sum(self.amp(acc)*self.mask);outer=self.sum(self.amp(acc)*(~self.mask));del acc
  # Lower bound on ||(I-P_N) N||/||N||, modulo floating-point error.
  return dict(residual_fraction_lower_estimate=float(np.sqrt(outer/max(low+outer,1e-300))),omitted_to_retained_lower_estimate=float(np.sqrt(outer/max(low,1e-300))))

def step(g,v,nu,h,a):
 acc=a.copy();acc*=h/6;a*=h/2;a+=v
 b,_=g.rhs(a,nu);del a
 for i in range(3):acc[i]+=(h/3)*b[i]
 b*=h/2;b+=v;c,_=g.rhs(b,nu);del b
 for i in range(3):acc[i]+=(h/3)*c[i]
 c*=h;c+=v;d,_=g.rhs(c,nu);del c
 v+=acc;del acc;d*=h/6;v+=d;return g.project(v)

def validate():
 old=ref.Grid(32);g=Grid(32,'f64',2);s=ref.Grid(24);v,_=ref.optimize(s,3,144,.0005,35);v=g.pad(v,s);r=old.rhs(v,.0005);a,_=g.rhs(v,.0005)
 err=np.linalg.norm(a-r)/np.linalg.norm(r);assert err<2e-12,err
 h=.0005;u=v.copy();a=old.rhs(u,.0005);b=old.rhs(u+h*a/2,.0005);c=old.rhs(u+h*b/2,.0005);d=old.rhs(u+h*c,.0005);expected=old.proj(u+h/6*(a+2*b+2*c+d));a,_=g.rhs(v,.0005);got=step(g,v.copy(),.0005,h,a);e=np.linalg.norm(got-expected)/np.linalg.norm(expected);assert e<2e-12,e
 for _ in range(40):a,_=g.rhs(got,.0005);got=step(g,got,.0005,.001,a)
 full=ref.tangent(old,got,.0005)['nonlinear_residual_relative'];lower=g.residual(got)['residual_fraction_lower_estimate'];assert 0<lower<=full+2e-12,(lower,full)
 print('SELFTEST',json.dumps(dict(rhs_relative=err,step_relative=e,residual_lower=lower,residual_full=full)),flush=True)


def balance(rows, nu):
    """Report both quadratures of E'=-nu G on the actual, possibly uneven mesh."""
    t, E, G, dG = np.array([[x[k] for k in ("t", "E", "G", "Gdot")] for x in rows]).T
    h = np.diff(t)
    if np.any(h <= 0):
        raise ValueError("non-increasing trace")
    trap = np.trapezoid(G, t)
    # Integrate the cubic interpolant matching G and its RHS derivative at both ends.
    hermite = trap - np.dot(h*h, np.diff(dG)) / 12
    return dict(energy_balance_relative=abs(E[-1]-E[0]+nu*trap)/E[0],
                energy_balance_hermite_relative=abs(E[-1]-E[0]+nu*hermite)/E[0])


def fingerprint(a):
    return hashlib.sha256(np.ascontiguousarray(a).view(np.uint8)).hexdigest()


def read_state(folder, g, nu, cfl, target, initial_sha):
    """Accept the original matched pair, or the trace embedded in a new checkpoint."""
    with np.load(folder / "checkpoint.npz", allow_pickle=False) as f:
        r = (json.loads(str(f["trace"])) if "trace" in f.files
             else json.loads((folder / "trace.json").read_text()))
        t = float(f["t"])
        if int(f["n"]) != g.n or float(f["nu"]) != nu or r["t"] != t:
            raise ValueError("checkpoint and trace disagree on grid, viscosity or time")
        v = f["v"]
    config = dict(n=g.n, nu=nu, cfl=cfl, initial_sha256=initial_sha,
                  precision="f64" if g.real == np.float64 else "f32")
    for key, expected in config.items():
        if r[key] != expected:
            raise ValueError(f"restart mismatch: {key}")
    if not (0 <= t < target - 1e-12) or r["steps"] < 0:
        raise ValueError("target must follow checkpoint")
    if v.shape != (3, *g.k2.shape) or v.dtype != g.comp or not np.isfinite(v).all():
        raise ValueError("invalid checkpoint shape, dtype or values")
    if "field_sha256" in r and fingerprint(v) != r["field_sha256"]:
        raise ValueError("field checksum mismatch")
    rows = r["rows"]
    if rows[0]["t"] != 0 or rows[-1]["t"] != t or any(x["t"] > t for x in r["audits"]):
        raise ValueError("invalid checkpoint history")
    balance(rows, nu)
    if np.any(v[:, ~g.mask]):
        raise ValueError("field outside Galerkin mask")
    tol = 1e-11 if g.real == np.float64 else 2e-5
    power = g.amp(v)
    E, G = g.sum(power)/2, g.sum(power*g.k2)
    if not np.allclose([E,G], [rows[-1]["E"], rows[-1]["G"]], rtol=tol, atol=0):
        raise ValueError("checkpoint and last diagnostics disagree")
    return v, r


def run(a):
    start = time.monotonic()
    if a.resume and a.out.resolve() == a.resume.resolve():
        raise ValueError("keep the source checkpoint in a separate directory")
    if a.n < 24 or a.n % 2 or not all(np.isfinite(x) and x > 0 for x in
                                      (a.nu, a.T, a.cfl, a.minutes)):
        raise ValueError("need even n >= 24 and finite positive run parameters")
    source = ref.Grid(24)
    initial = a.resume / "initial.npz" if a.resume else a.initial
    if initial:
        with np.load(initial, allow_pickle=False) as f:
            base = f["v"]
    else:
        opts = [ref.optimize(source,i,144,.0005,35) for i in range(4)]
        base, info = max(opts, key=lambda x:x[1]["optimized"])
        print("OPTIMIZATION", info, flush=True)
    sha = fingerprint(base)
    g = Grid(a.n, a.precision, a.workers)
    if a.resume:
        v, r = read_state(a.resume, g, a.nu, a.cfl, a.T, sha)
        t, j = r["t"], r["steps"]
        r.setdefault("restarts", []).append(dict(t=t, steps=j, elapsed=r["elapsed"],
                                                 previous_target=r["T"], status=r["status"]))
        print("RESUME", json.dumps(r["restarts"][-1]), flush=True)
        for key in ("field_sha256", "energy_balance_relative", "energy_balance_hermite_relative"):
            r.pop(key, None)
    else:
        v = g.pad(base, source)
        t, j = 0., 0
        r = dict(n=a.n, precision=a.precision, cfl=a.cfl, nu=a.nu, initial_sha256=sha,
                 rows=[], audits=[], elapsed=0., peak_rss_kib=0)
    a.out.mkdir(parents=True, exist_ok=True)
    np.savez(a.out / "initial.npz", v=base, n=source.n)
    rows, audits = r["rows"], r["audits"]
    previous, old_peak = r["elapsed"], r["peak_rss_kib"]
    hmin, hmax = (r["hmin"],r["hmax"]) if j else (float("inf"),0.)
    r.update(T=a.T, status="RUNNING")
    # Replay the original increments, including their floating-point rounding.
    next_sample = .01
    while next_sample <= t + 1e-12:
        next_sample += .01

    def save(checkpoint=False):
        r.update(t=t, steps=j, hmin=hmin if j else None, hmax=hmax if j else None,
                 elapsed=previous+time.monotonic()-start,
                 peak_rss_kib=max(old_peak,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
        r.pop("field_sha256", None)
        if checkpoint:
            r["field_sha256"] = fingerprint(v)
            tmp = a.out / "checkpoint.tmp"
            with tmp.open("wb") as stream:
                np.savez(stream, v=v, n=a.n, t=t, nu=a.nu, trace=json.dumps(r,allow_nan=False))
            tmp.replace(a.out / "checkpoint.npz")
        tmp = a.out / "trace.tmp"
        tmp.write_text(json.dumps(r,indent=2,allow_nan=False))
        tmp.replace(a.out / "trace.json")

    def record():
        row = g.diag(v,t,a.nu)
        rows.append(row)
        print(json.dumps(row),flush=True)

    def audit():
        if not any(abs(x["t"]-t) < 1e-12 for x in audits):
            z = dict(t=t, **g.residual(v))
            audits.append(z)
            print("RESIDUAL",json.dumps(z),flush=True)

    if not a.resume:
        record()
    save(checkpoint=True)
    if a.resume and t > 0:
        audit()
    while t < a.T-1e-12:
        if time.monotonic()-start > a.minutes*60:
            r["status"] = "PARTIAL_TIME_BUDGET"
            break
        A,m = g.rhs(v,a.nu,True)
        h = min(.0025*(a.cfl/.25), a.T-t, next_sample-t,
                a.cfl*(2*np.pi/a.n)/max(m["speed_max"],1e-15),
                .3*(a.cfl/.25)/max(a.nu*g.diffmax,1e-15))
        if h < 1e-10:
            raise RuntimeError("step too small, no continuum inference")
        v = step(g,v,a.nu,h,A)
        del A
        t += h
        j += 1
        hmin, hmax = min(hmin,h), max(hmax,h)
        if not np.isfinite(v).all():
            raise RuntimeError("nonfinite numerical field")
        if t >= next_sample-1e-12 or t >= a.T-1e-12:
            record()
            next_sample += .01
            save(checkpoint=bool(a.resume) or round(t*100)%2 == 0 or t >= a.T-1e-12)
            if a.resume or any(abs(t-q)<1e-10 for q in [.06,.10,.12,a.T]):
                audit()
    if r["status"] == "RUNNING":
        r["status"] = "COMPLETED"
    if abs(rows[-1]["t"]-t)>1e-12:
        record()
    r.update(balance(rows,a.nu))
    save(checkpoint=True)
    print("SUMMARY",json.dumps({k:v for k,v in r.items() if k!="rows"}),flush=True)
    return r


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--out",type=Path)
    p.add_argument("--n",type=int,default=32)
    p.add_argument("--precision",choices=["f32","f64"],default="f64")
    p.add_argument("--cfl",type=float,default=.25)
    p.add_argument("--T",type=float,default=.12)
    p.add_argument("--nu",type=float,default=.0005)
    p.add_argument("--minutes",type=float,default=300)
    p.add_argument("--workers",type=int,default=2)
    p.add_argument("--selftest",action="store_true")
    group = p.add_mutually_exclusive_group()
    group.add_argument("--initial",type=Path)
    group.add_argument("--resume",type=Path,help="Directory with checkpoint, trace and initial data")
    a = p.parse_args()
    if a.selftest:
        validate()
        return
    if not a.out:
        p.error("--out is required")
    if run(a)["status"] != "COMPLETED":
        raise SystemExit(2)


if __name__ == "__main__":
    main()
