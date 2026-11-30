"""Exact, untruncated Fourier algebra for finite Navier–Stokes references."""

from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from math import factorial, isqrt
import re


MAX_MODES = 8
MAX_WAVE = 8192
MAX_PAIR_PRODUCTS = 250_000
ZERO = (0, 0, 0)
READ_RATIONAL = re.compile(r"[+-]?[0-9]{1,7}(?:/[1-9][0-9]{0,6})?")
CAPS = tuple(Fraction(i, 16) for i in range(1, 15))
DIFFUSION_RESERVE = Fraction(1, 16)
CERTIFICATE_CLAIM = "NS_PERIODIC_REGULARITY_CERTIFIED"
PLANAR_CLAIM = "NS_PLANAR_REDUCTION_VERIFIED"


class WorkLimit(ArithmeticError):
    """The finite algebra exceeded the configured work for one product."""


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def rational(value):
    if type(value) is int and abs(value) <= 9_999_999:
        return Fraction(value)
    if type(value) is str and READ_RATIONAL.fullmatch(value):
        return Fraction(value)
    raise ValueError("Expected a bounded exact integer or ratio such as '1/2'.")


def parse(task):
    """Normalize with τ=νt and U=u/ν, without changing the periodic domain."""
    required = {"kind", "viscosity", "modes"}
    if type(task) is not dict or not required <= task.keys() or set(task) - required - {"max_order", "memory_only", "method"}:
        raise ValueError("Navier–Stokes requires kind, viscosity and modes.")
    order = task.get("max_order", 2)
    if task["kind"] != "navier_stokes" or type(order) is not int or order not in (0, 1, 2, 3):
        raise ValueError("Use navier_stokes with max_order 0, 1, 2 or 3.")
    if "method" in task and (order != 3 or task["method"] not in ("vector_abel", "time_ordered", "local_bootstrap", "shear_switch", "signed_bootstrap", "strain_bootstrap", "adaptive_bootstrap", "renewal_bootstrap", "matrix_bootstrap", "energy_matrix_bootstrap", "triad_bootstrap", "continuous_bootstrap", "rational_bootstrap", "optimized_bootstrap", "minimax_bootstrap", "adaptive_minimax_bootstrap", "temporal_minimax_bootstrap")):
        raise ValueError("The selected reconstruction method requires max_order=3.")
    if type(task.get("memory_only", False)) is not bool:
        raise ValueError("memory_only must be a boolean.")
    viscosity = rational(task["viscosity"])
    if viscosity <= 0:
        raise ValueError("Viscosity must be strictly positive.")
    modes = task["modes"]
    if type(modes) is not list or len(modes) > MAX_MODES:
        raise ValueError(f"Supply at most {MAX_MODES} real trigonometric modes.")
    fields = []
    visited = set()
    for mode in modes:
        if type(mode) is not dict or set(mode) != {"k", "wave", "amplitude"}:
            raise ValueError("Modes require k, wave and amplitude.")
        wave, amplitude = mode["k"], mode["amplitude"]
        if type(wave) is not list or len(wave) != 3 or any(type(x) is not int or abs(x) > MAX_WAVE for x in wave) or not any(wave):
            raise ValueError(f"Use a nonzero integer wavevector with components bounded by {MAX_WAVE}.")
        k = tuple(wave)
        opposite = tuple(-x for x in k)
        phase = {"cos": 0, "sin": 1}.get(mode["wave"])
        key = (min(k, opposite), phase)
        if phase is None or key in visited:
            raise ValueError("Use sin or cos and combine repeated modes of the same wave type.")
        visited.add(key)
        if type(amplitude) is not list or len(amplitude) != 3:
            raise ValueError("Amplitude must have three rational components.")
        v = tuple(rational(x) / (2 * viscosity) for x in amplitude)
        if dot(k, v):
            raise ValueError("Each trigonometric mode must be divergence-free (k·amplitude=0).")
        if any(v):
            rate = dot(k, k)
            fields.append({(k, rate, 0, phase): tuple((-1)**phase * x for x in v), (opposite, rate, 0, phase): v})
    return viscosity, order, combine(*((1, field) for field in fields))


def accumulate(out, key, vector, factor):
    slot = out[key]
    for i, value in enumerate(vector):
        slot[i] += factor * value


def vector_map():
    return defaultdict(lambda: [0, 0, 0])


def clean(out):
    return {k: tuple(v) for k, v in out.items() if any(v)}


def combine(*weighted_fields):
    out = vector_map()
    for factor, field in weighted_fields:
        if factor:
            for key, v in field.items():
                accumulate(out, key, v, factor)
    return clean(out)


def nonlinear(left, right, check=lambda: None):
    """Negative projected advection, with real and imaginary parts separate."""
    if len(left) * len(right) > MAX_PAIR_PRODUCTS:
        raise WorkLimit("Fourier pair budget exhausted.")
    out = vector_map()
    for (p, m, h, a), u in left.items():
        check()
        for (q, n, g, b), v in right.items():
            factor = dot(u, q)
            if not factor:
                continue
            k = tuple(x + y for x, y in zip(p, q))
            if k == ZERO:  # Mean advection vanishes for solenoidal inputs.
                continue
            phase = (a + b - 1) % 4
            accumulate(out, (k, m + n, h + g, phase % 2), v, -factor if phase >= 2 else factor)
    for (k, m, h, phase), v in out.items():
        longitudinal = Fraction(dot(k, v), dot(k, k))
        out[k, m, h, phase] = [x - longitudinal * y for x, y in zip(v, k)]
    return clean(out)


def heat(field):
    out = vector_map()
    for (k, rate, power, phase), v in field.items():
        accumulate(out, (k, rate, power, phase), v, dot(k, k) - rate)
        if power:
            accumulate(out, (k, rate, power - 1, phase), v, power)
    return clean(out)


def duhamel(forcing):
    out = vector_map()
    for (k, rate, power, phase), v in forcing.items():
        natural = dot(k, k)
        delta = natural - rate
        if delta == 0:
            accumulate(out, (k, natural, power + 1, phase), v, Fraction(1, power + 1))
            continue
        coefficient = Fraction(1, delta)
        for j in range(power, -1, -1):
            accumulate(out, (k, rate, j, phase), v, coefficient)
            if j:
                coefficient *= Fraction(-j, delta)
        accumulate(out, (k, natural, 0, phase), v, -coefficient)
    return clean(out)


def initial(field):
    out = vector_map()
    for (k, _, power, phase), v in field.items():
        if not power:
            accumulate(out, (k, phase), v, 1)
    return clean(out)


def planar_axis(field):
    return next((i for i in range(3) if all(k[i] == 0 for k, _, _, _ in field)), None)


@lru_cache(maxsize=4096)
def moment(rate, power):
    return Fraction(factorial(power), rate ** (power + 1))


@lru_cache(maxsize=2048)
def inverse_wave_bound(k):
    scale = 1024
    return Fraction(scale, isqrt(dot(k, k) * scale**2))


def envelope(field, weighted):
    groups = defaultdict(dict)
    for (k, rate, power, phase), vector in field.items():
        for component, value in enumerate(vector):
            if value:
                groups[k, power, phase, component][rate] = value
    out = defaultdict(Fraction)
    for (k, power, _, _), rates in groups.items():
        weight = inverse_wave_bound(k) if weighted else 1
        prefix = Fraction(0)
        previous = Fraction(0)
        for rate, value in sorted(rates.items()):
            prefix += value
            current = abs(prefix) * weight
            out[rate, power] += current - previous
            previous = current
    return {k: v for k, v in out.items() if v}


def majorants(reference, residual):
    a, f = envelope(reference, False), envelope(residual, True)
    if len(a)**2 > MAX_PAIR_PRODUCTS:
        raise WorkLimit("Reference envelope product budget exhausted.")
    b = sum((x * moment(m, h) for (m, h), x in f.items()), Fraction(0))
    j = sum((x * y * moment(m + n, h + g) for (m, h), x in a.items() for (n, g), y in a.items()), Fraction(0))
    if b < 0 or j < 0:
        raise ArithmeticError("An envelope integral must be nonnegative.")
    return b, j


def ratio_bound(b, j, cap):
    if b == 0:
        return Fraction(0)
    exponent = j / (1 - cap - DIFFUSION_RESERVE)
    terms = 32
    tail_ratio = exponent / (terms + 2)
    if tail_ratio >= 1:
        return None
    term = total = Fraction(1)
    for index in range(1, terms + 1):
        term *= exponent / index
        total += term
    return (b / cap) * (total + term * exponent / (terms + 1) / (1 - tail_ratio))


def diagnostics(w, nl, viscosity):
    u = initial(w)
    convection = initial(nl)
    energy = sum((dot(v, v) for v in u.values()), Fraction(0)) / 2
    enstrophy = sum(dot(k, k) * dot(v, v) for (k, _), v in u.items())
    palinstrophy = sum(dot(k, k)**2 * dot(v, v) for (k, _), v in u.items())
    rates = [(k, dot(v, convection.get((k, p), ZERO))) for (k, p), v in u.items()]
    q0 = sum(x for k, x in rates if k[2] == 0)
    q1 = sum(x for k, x in rates if k[2] != 0)
    if q0 + q1:
        raise ArithmeticError("Projected advection did not conserve kinetic energy.")
    wprime = 2 * (sum(dot(k, k) * x for k, x in rates) - palinstrophy)
    # Each sector is an orthogonal Fourier projection. These are initial-time
    # exact diagnostics, not a continuation certificate or a closure assumption.
    # Report all axes, so a choice of the planar reference is not hardcoded.
    def inner(field, rhs):
        return 2 * sum((dot(k,k) * dot(v, rhs.get((k,p), ZERO))
                        for (k,p),v in field.items()), Fraction(0))

    def sector(field, rhs):
        e = sum((dot(v,v) for v in field.values()), Fraction(0))/2
        z = sum((dot(k,k)*dot(v,v) for (k,_),v in field.items()), Fraction(0))
        diss = -2 * sum((dot(k,k)**2*dot(v,v)
                         for (k,_),v in field.items()), Fraction(0))
        prod = inner(field,rhs)
        return {"energy":str(e*viscosity**2),
                "enstrophy":str(z*viscosity**2),
                "nonlinear_rate":str(prod*viscosity**3),
                "viscous_rate":str(diss*viscosity**3),
                "rate":str((prod+diss)*viscosity**3)}

    split = {}
    for axis in range(3):
        base = {key:v for key,v in w.items() if key[0][axis]==0}
        perturb = {key:v for key,v in w.items() if key[0][axis]!=0}
        base_u,perturb_u = initial(base),initial(perturb)
        base_self = initial(nonlinear(base,base))
        perturb_self = initial(nonlinear(perturb,perturb))
        a,b = sector(base_u,convection),sector(perturb_u,convection)
        if Fraction(a["rate"])+Fraction(b["rate"]) != wprime*viscosity**3:
            raise ArithmeticError("Sector enstrophy budget does not close.")
        split["xyz"[axis]] = {
            "mean":a,"fluctuation":b,
            "mean_self_nonlinear_rate":str(inner(base_u,base_self)*viscosity**3),
            "mean_from_fluctuation_rate":str((inner(base_u,convection)-inner(base_u,base_self))*viscosity**3),
            "fluctuation_self_nonlinear_rate":str(inner(perturb_u,perturb_self)*viscosity**3),
            "fluctuation_from_mean_rate":str((inner(perturb_u,convection)-inner(perturb_u,perturb_self))*viscosity**3),
        }
    return {"energy": str(energy * viscosity**2), "enstrophy": str(enstrophy * viscosity**2),
            "enstrophy_rate": str(wprime * viscosity**3), "z_mean_energy_exchange": str(q0 * viscosity**3),
            "z_fluctuation_energy_exchange": str(q1 * viscosity**3),
            "initial_nonlinear_enstrophy_rate":str((wprime+2*palinstrophy)*viscosity**3),
            "initial_viscous_enstrophy_rate":str(-2*palinstrophy*viscosity**3),
            "initial_sector_balance":split,
            "diagnostic_scope":"Exact initial-time volume-normalized Fourier budget only; no time-uniform bound."}
