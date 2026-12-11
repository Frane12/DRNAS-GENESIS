"""Deterministic spatial fallback for the original periodic case 4.

Rebuild a quadratic, exactly solenoidal Fourier reference from the original
data. K limits the reference, NEVER the residual. Each trial is regenerated;
no writable checkpoint supplies a norm premise or a new initial condition.
"""
import hashlib
import json
import sys
from pathlib import Path
from fractions import Fraction as Q
import build_cases as b

g = b.g
# (reference cutoff, time steps), fixed bounded search policy
CANDIDATES = ((3, 4), (3, 8), (4, 4))
NU, AMP, T = Q(1, 50), Q(1, 5), Q(1, 5)


def original():
    init = {}
    for k, v in [((1,0,1),(1,2,-1)), ((0,1,1),(2,1,-1)), ((1,1,0),(1,-1,2))]:
        a = g.mul(AMP/2, v)
        init[k] = a
        init[g.mul(-1,k)] = g.mul(-1,a)
    return init


def make_reference(cutoff, steps):
    if (cutoff, steps) not in CANDIDATES:
        raise ValueError("Unsupported candidate")
    if hashlib.sha256(Path(g.__file__).read_bytes()).hexdigest() != b.PIN:
        raise ValueError("Pinned generator changed")
    old = g.K
    try:
        g.K = cutoff
        h = T/steps
        init = original()
        a0 = g.quant(init)
        if g.physical(a0) != init:
            raise ValueError("Initial state changed")
        reference = []
        for _ in range(steps):
            aa = [a0]
            for j in range(2):
                diffusion = {k:g.mul(-NU*g.dot(k,k)/g.M,v) for k,v in aa[j].items()}
                nonlinear = [g.sc(Q(1,g.M*g.M),g.projected(g.conv(aa[i],aa[j-i]))) for i in range(j+1)]
                aa.append(g.quant(g.sc(h/Q(j+1),g.sumfields(diffusion,*nonlinear))))
            reference.append([{','.join(map(str,k)):v for k,v in a.items()} for a in aa])
            a0 = g.sumfields(*aa)
        return dict(nu=str(NU),amp=str(AMP),h=str(h),steps=steps,geometry=1,
                    M=g.M,reference=reference)
    finally:
        g.K = old


def verify_reference(ref, cutoff, steps):
    """Check all premises needed to feed the original full-residual adapter."""
    if (cutoff, steps) not in CANDIDATES:
        raise ValueError("Unsupported candidate")
    if (ref['nu'],ref['amp'],ref['h'],ref['steps'],ref['geometry'],ref['M']) != (
            str(NU),str(AMP),str(T/steps),steps,1,g.M):
        raise ValueError("Changed original parameters")
    if len(ref['reference']) != steps:
        raise ValueError("Wrong number of intervals")
    previous = original()
    for segment in ref['reference']:
        if len(segment) != 3:
            raise ValueError("Reference must be quadratic")
        fields = []
        for raw in segment:
            field = {}
            for key, value in raw.items():
                k = tuple(map(int,key.split(',')))
                if (len(k)!=3 or ','.join(map(str,k))!=key or not any(k)
                    or max(map(abs,k))>cutoff or len(value)!=3
                    or any(type(x) is not int or abs(x)>10**16 for x in value)
                    or not any(value)):
                    raise ValueError("Invalid reference coefficient")
                field[k] = tuple(value)
            for k,v in field.items():
                if g.dot(k,v)!=0 or field.get(g.mul(-1,k))!=g.mul(-1,v):
                    raise ValueError("Not real solenoidal")
            fields.append(g.physical(field))
        if fields[0] != previous:
            raise ValueError("Reference reset or jump")
        previous = g.sumfields(*fields)
    task = b.convert(ref)  # all convolution modes, including outside cutoff
    if sum(Q(s['duration']) for s in task['segments']) != T:
        raise ValueError("Changed horizon")
    return task


def main():
    level = int(sys.argv[1])
    if not 3 <= level < 3+len(CANDIDATES):
        raise ValueError("Unknown spatial level")
    cutoff,steps = CANDIDATES[level-3]
    ref = make_reference(cutoff,steps)
    task = verify_reference(ref,cutoff,steps)
    # The caller uses a fresh temporary output path; no cache is accepted here.
    Path(sys.argv[2]).write_text(json.dumps(dict(reference=ref,task=task,
        cutoff=cutoff,steps=steps),allow_nan=False))
if __name__ == '__main__':
    main()
