"""Finite-time spatial strain bound after an unsuccessful signed bootstrap."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt

from . import ns60, ns61, ns62, ns_fourier as ns

WEIGHT_SCALE = 8
MAX_STEPS = 1024
MIN_STEP = F(1, 2**23)
MAX_STEP = F(1, 256)
REPORT_VERSION = "periodic-weighted-h3-prefix-v1"


@lru_cache(maxsize=1)
def gradient_constant():
    """Cauchy-Schwarz for sum |k| |e_k| with weight (1+|k|/K)^3."""
    k = WEIGHT_SCALE
    nmax = 64
    series = sum((24*n*n+2)*min(3*F(n*n)/(1+F(n,k))**6, F(k**6,n**4))
                 for n in range(1,nmax+1))
    tail = k**6*(F(24,nmax)+F(2,3*nmax**3))
    return ns60.sqrt_upper(series+tail)


def envelopes(task, check):
    _, _, initial = ns.parse(task)
    ref, residual = ns62.renewal_recipe(ns.initial(initial), 6, 32, check)
    linear, near, residual_square = defaultdict(F), defaultdict(F), defaultdict(F)
    for (wave, _, degree, _), vec in ref.items():
        check()
        k2 = ns.dot(wave,wave)
        r = ns60.sqrt_upper(k2)
        scale = WEIGHT_SCALE
        # Solenoidality gives |(v.z)(k.z)| <= |v||k||z|^2 / 2.
        # The symmetric part of the rank-one gradient costs r*amp/2.
        coeff = (2*r + F(21,4)*k2/scale + F(9,2)*r*k2/scale**2
                 + F(11,8)*k2**2/scale**3)
        amp = ns60.sqrt_upper(ns.dot(vec,vec))
        linear[degree] += coeff*amp
        # For a radius pi/8 ball, E[1-cos(k.x)] <= |k|^2 R^2/10.
        multiplier = min(2, F(22,7)**2*k2/640)
        near[degree] += 2*multiplier*r*amp
    for (wave, _, degree, _), vec in residual.items():
        check()
        r = ns60.sqrt_upper(ns.dot(wave,wave))
        residual_square[degree] += (1+r/WEIGHT_SCALE)**6*ns.dot(vec,vec)
    force = {h:ns60.sqrt_upper(value) for h,value in residual_square.items()}
    def coefficients(poly):
        return [ns61.up(poly.get(h,0)) for h in range(max(poly,default=0)+1)]
    return tuple(map(coefficients,(linear,near,force)))


def polynomial(coeffs, t):
    val = F(0)
    for coeff in reversed(coeffs):
        val = val*t+coeff
    return ns61.up(val)


def propose_cap(x, dt, linear, force, quadratic):
    # A linear supersolution from x to b closes if
    # x + dt*(force + linear*b + quadratic*b^2) <= b.
    slope = 1-dt*linear
    if slope <= 0:
        return None
    base = x+dt*force
    disc = slope**2-4*dt*quadratic*base
    if disc < 0:
        return None
    grid = ns61.S
    root_below = F(isqrt(disc.numerator*grid**2//disc.denominator),grid)
    cap = ns61.up(2*base/(slope+root_below))
    if x+dt*(force+linear*cap+quadratic*cap**2) <= cap:
        return cap
    return None


def search(task, check):
    linear, near, force = envelopes(task, check)
    c = gradient_constant()
    t = x = integrated = F(0)
    dt = MAX_STEP
    schedule = []
    try:
        while len(schedule)<MAX_STEPS and dt>=MIN_STEP:
            check()
            end = t+dt
            growth, residual = polynomial(linear,end), polynomial(force,end)
            cap = propose_cap(x,dt,growth,residual,7*c)
            if cap is None or dt*(growth+14*c*cap)>F(1,8):
                dt /= 2
                continue
            integrated = ns61.up(integrated+dt*(polynomial(near,end)+4*c*cap))
            schedule.append([str(dt),str(cap)])
            x,t = cap,end
        stopped = "STEP_LIMIT" if len(schedule)==MAX_STEPS else "MIN_STEP"
    except TimeoutError:
        stopped = "DEADLINE"
    return {"version":REPORT_VERSION, "task_sha256":ns61.digest(task),
            "scope":"FINITE_INTERVAL_ONLY", "normalized_end":str(t),
            "physical_end":str(t/ns.rational(task["viscosity"])),
            "near_viscous_integral_upper":str(integrated), "radius":"pi/8",
            "schedule":schedule,"stop":stopped}


def replay(task, report, check=lambda:None):
    """Rebuild the full residual and verify each supplied supersolution."""
    try:
        if (report["version"] != REPORT_VERSION or report["task_sha256"] != ns61.digest(task)
                or report["scope"] != "FINITE_INTERVAL_ONLY" or report["radius"] != "pi/8"
                or task.get("method") != "signed_bootstrap"):
            return False
        schedule = report["schedule"]
        if not isinstance(schedule,list) or not 0<len(schedule)<=MAX_STEPS:
            return False
        linear, near, force = envelopes(task,check)
        c = gradient_constant()
        t = x = integrated = F(0)
        for row in schedule:
            check()
            if type(row) is not list or len(row)!=2 or any(type(v) is not str or len(v)>150 for v in row):
                return False
            dt,cap = map(F,row)
            if not MIN_STEP<=dt<=MAX_STEP or cap<x:
                return False
            t += dt
            rhs = polynomial(force,t)+polynomial(linear,t)*cap+7*c*cap**2
            if cap-x < dt*rhs:
                return False
            integrated = ns61.up(integrated+dt*(polynomial(near,t)+4*c*cap))
            x = cap
        return (report["normalized_end"]==str(t) and
                report["physical_end"]==str(t/ns.rational(task["viscosity"])) and
                report["near_viscous_integral_upper"]==str(integrated))
    except (KeyError,TypeError,ValueError,ArithmeticError):
        return False
