"""Separate changes in the first accepted step from changes in the record event.
Time-discrete MAC exports, local FP64 model and a fixed Fourier receiver.
"""
import json
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import simpson

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE / "mobile64"))
from forecast import MAC, ip
from measure import read


def full_spectrum(v):
    return np.fft.fftn(v, axes=(-3, -2, -1), norm="forward")


def step_error(a, b):
    # All Fourier coefficients, including the Nyquist faces, on the same MAC grid.
    n = a.shape[-1]
    k = np.rint(n*np.fft.fftfreq(n))
    z, y, x = np.meshgrid(k, k, k, sparse=True, indexing="ij")
    weight = (1+x*x+y*y+z*z)**2
    low = np.maximum(np.maximum(abs(z), abs(y)), abs(x)) < n//2
    diff = np.sum(abs(full_spectrum(a-b))**2, axis=0)
    ref = np.sum(abs(full_spectrum(b))**2, axis=0)
    def rel(w):
        return np.sqrt(np.sum(w*diff)/np.sum(w*ref))
    return dict(L2=rel(1), H2=rel(weight), H2_common=rel(weight*low))


class Receiver:
    """Full complex FFT. Sum both members of each real-field conjugate pair."""
    def __init__(self, grid):
        n = grid.n
        k = np.rint(n*np.fft.fftfreq(n))
        z, y, x = np.meshgrid(k, k, k, sparse=True, indexing="ij")
        r2 = x*x + y*y + z*z
        self.mask = (r2 > 1) & (r2 <= 64)
        self.modes = ((abs(x)==1) & (abs(y)==1) & (z==0))[self.mask]
        lam = sum((2/grid.h*np.sin(np.pi*j/n))**2 for j in (x,y,z))
        self.r = grid.nu*lam[self.mask]

    def coeff(self, u):
        return full_spectrum(u)[:,self.mask]

    def bridge(self, a, b, duration):
        r = self.r
        p = np.exp(-duration*r)
        w = 2*r/(-np.expm1(-2*r*duration))
        error = a-p*b
        # cost and optimal reverse residual at start and end
        return w*np.sum(abs(error)**2,axis=0), -w*error, -p*w*error

    def audit(self, grid, u, times, action, simpson_A):
        a, x, b = [self.coeff(v) for v in u]
        m, t = times
        assert t > m > 0
        fx, fb = [grid.rhs(v) for v in u[1:]]
        vx, vb = self.coeff(fx), self.coeff(fb)
        rm = vx-self.r*x
        rt = vb-self.r*b
        residual = fb-grid.nu*grid.Lh(u[2])
        rate = ip(residual,residual)
        c0, _, end0 = self.bridge(a,x,m)
        c1, start1, end1 = self.bridge(x,b,t-m)
        c2, _, end2 = self.bridge(a,b,t)
        per_mode = c0+c1-c2
        J = per_mode.sum()
        rho = J/action
        def norm2(v):
            return float(np.vdot(v,v).real)
        jm = norm2(rm-start1)-norm2(rm-end0)
        jt = norm2(rt-end2)-norm2(rt-end1)
        # Central differences, using the alternative completed-square expression.
        def excess(s, u):
            X, B = x+s*vx, b+u*vb
            d, h = m+s, t+u-m-s
            r = self.r
            den = np.sinh(r*(d+h))
            middle = (np.sinh(r*h)*a+np.sinh(r*d)*B)/den
            w = r/np.tanh(r*d) + r/np.tanh(r*h)
            return np.sum(w*abs(X-middle)**2)
        eps = 1e-5
        dm = (excess(eps,0)-excess(-eps,0))/(2*eps)
        dt = (excess(0,eps)-excess(0,-eps))/(2*eps)
        np.testing.assert_allclose([J,jm,jt],[excess(0,0),dm,dt],rtol=0,atol=5e-9)
        energies = [0.5*norm2(v[:,self.modes]) for v in [x,b]]
        # Exact Duhamel endpoint decomposition on the two dominant pairs.
        # The difference includes truncation and time-stepping defects of the fields.
        heat = (np.exp(-self.r*(t-m))*x)[:,self.modes]
        new = b[:,self.modes]-heat
        inherited, renewal = 0.5*norm2(heat), 0.5*norm2(new)
        cross = float(np.vdot(heat,new).real)
        np.testing.assert_allclose(inherited+renewal+cross,energies[1],atol=2e-15,rtol=0.)
        thermal_110 = dict(heat_E=inherited,renewal_E=renewal,interference=cross,
                           heat_fraction=inherited/energies[0],
                           cosine=cross/(2*np.sqrt(inherited*renewal)),
                           norm_ratio=np.sqrt(renewal/inherited))
        return dict(times=times,thermal_110=thermal_110,A_R=action,A_R_simpson=simpson_A,J=J,rho=rho,
                    rho_simpson=J/simpson_A,share_110=per_mode[self.modes].sum()/J,
                    energies_110=energies,retained=energies[1]/energies[0],
                    J_m=jm,J_t=jt,J_m_fd=dm,J_t_fd=dt,A_t=rate,
                    rho_m=jm/action,rho_t=(jt-rho*rate)/action)


def hermite(grid, u, v, t0, t1, target):
    """Independent two-sided interpolation of velocity, then solve Z=target."""
    dt = t1-t0
    f, g = grid.rhs(u), grid.rhs(v)
    basis = [u, dt*f, v, dt*g]
    gram = np.array([[ip(x,Ly) for x in basis] for Ly in map(grid.Lh,basis)])
    def coeff(s):
        return np.array([1-3*s*s+2*s**3,s*(1-s)**2,3*s*s-2*s**3,s*s*(s-1)])
    def gap(s):
        w = coeff(s)
        return w@gram@w-target
    lo, hi = 0., 1.
    assert gap(lo)<0<gap(hi)
    for _ in range(50):
        mid = (lo+hi)/2
        if gap(mid)<0:
            lo = mid
        else:
            hi = mid
    s = (lo+hi)/2
    return t0+s*dt, sum(w*q for w,q in zip(coeff(s),basis))


def snapshots(run, forecast):
    grid = MAC(run["n"],run["nu"])
    receiver = Receiver(grid)
    initial = grid.project(run["fields"][0][:3])
    f = run["f"]
    assert run["name"]==forecast["file"]
    values = {k:[initial] for k in ("accepted","rk4","hermite")}
    times = {k:[] for k in values}
    checks = []
    for i, hit in enumerate(run["hits"]):
        p = forecast["results"][i]
        assert p["status"]=="local_MAC_FP64" and p["k"]==hit-1
        left = grid.project(run["fields"][hit-1][:3])
        right = grid.project(run["fields"][hit][:3])
        t0,t1 = f["t"][hit-1:hit+1]
        t_event = p["rk4_time"]
        target = f["Z"][0]*2**(i+1)
        assert t0 < t_event < t1 and abs(target-p["target"]) < 1e-13
        event = grid.rk4(left,t_event-t0,2)
        te2, state2 = hermite(grid,left,right,t0,t1,target)
        err = ip(event,grid.Lh(event))-target
        assert abs(err)<1e-8
        checks.append(dict(level=i+1,event_Z_defect=err,late_by=t1-t_event,
                           rk4_minus_hermite_time=t_event-te2,
                           method_difference=step_error(event,state2)))
        for kind,state,time in (("accepted",right,t1),("rk4",event,t_event),("hermite",state2,te2)):
            values[kind].append(state)
            times[kind].append(time)
    summary = {}
    k = run["hits"][1]
    for kind in values:
        if kind=="accepted":
            ts, r2 = f["t"][:k+1],f["R2"][:k+1]
        else:
            v = values[kind][2]
            residual = grid.rhs(v)-grid.nu*grid.Lh(v)
            ts = np.append(f["t"][:k],times[kind][1])
            r2 = np.append(f["R2"][:k],ip(residual,residual))
        summary[kind] = receiver.audit(grid,values[kind],times[kind],
                                       np.trapezoid(r2,ts),simpson(r2,x=ts))
    return dict(file=run["name"],checks=checks,**summary), values


def compare(first,second,output):
    coarse, fine = read(first), read(second)
    assert coarse["nu"]==fine["nu"] and coarse["n"]==fine["n"]==64
    np.testing.assert_array_equal(coarse["fields"][0][:3],fine["fields"][0][:3])
    results = {}
    arrays = {}
    for key,run,filename in (("coarse",coarse,"forecast_02.json"),("fine",fine,"half_forecast_02.json")):
        fc = json.loads((output/filename).read_text())
        results[key],arrays[key] = snapshots(run,fc)
    a, b = results["coarse"], results["fine"]
    change = {}
    for kind in arrays["coarse"]:
        x,y = a[kind],b[kind]
        dm,dt = np.subtract(x["times"],y["times"])
        # Linearized differential applied to the two offsets, averaged across runs.
        def shift(key,interval):
            return interval*(x[key]+y[key])/2
        sm,st = shift("rho_m",dm),shift("rho_t",dt)
        delta = x["rho"]-y["rho"]
        change[kind] = dict(dm=dm,dt=dt,delta_rho=delta,delta_rho_simpson=x["rho_simpson"]-y["rho_simpson"],
                            middle_shift=sm,terminal_shift=st,residual_after_shifts=delta-sm-st,
                            field_errors=[step_error(u,v) for u,v in
                                          zip(arrays["coarse"][kind][1:], arrays["fine"][kind][1:])])
    change["abs_ratio_reduction"]=abs(change["accepted"]["delta_rho"]/change["rk4"]["delta_rho"])
    results["coarse_minus_fine"]=change
    return results


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    print(json.dumps(compare(sys.argv[1],sys.argv[2],Path(sys.argv[3])),indent=2,allow_nan=False))
