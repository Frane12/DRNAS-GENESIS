"""Fail-closed translation of typed polynomial fields to GENESIS Lie-kernel input.
Only dimensionless real coordinates and one constant inverse-time factor are
supported. No arbitrary evaluation, floating coefficients, or domain cancellation.
"""
from fractions import Fraction as Q
import re
import math

DIMLESS = (0, 0, 0, 0, 0, 0, 0)
FREQUENCY = (0, 0, -1, 0, 0, 0, 0)

def normalize(task):
    """Return a scoped translation, or None outside the supported domain."""
    try:
        if not isinstance(task, dict):
            return None
        coords = task["coordinates"]
        variables = task["variables"]
        field = task["field"]
        if (not isinstance(coords, list) or not 1 <= len(coords) <= 4
                or any(type(x) is not str for x in coords)
                or len(set(coords)) != len(coords)
                or not isinstance(variables, dict)
                or not isinstance(field, list) or len(field) != len(coords)):
            return None
        def dimension(v):
            if type(v) is not list or len(v) not in (3, 7) or any(type(a) is not int for a in v):
                raise ValueError("dimension")
            return tuple(v) + (0,) * (7 - len(v))
        if any(dimension(variables[x]) != DIMLESS for x in coords):
            return None
        if "target_dimension" in task and dimension(task["target_dimension"]) != DIMLESS:
            return None
        params = set(variables) - set(coords)
        if len(params) != 1:
            return None
        param = next(iter(params))
        if dimension(variables[param]) != FREQUENCY:
            return None
        names = coords + [param]
        if any(not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]{0,23}", x) for x in names):
            return None
        n = len(coords)
        zero = (0,) * (n + 1)
        nodes = 0
        def checked(p):
            p = {e: c for e, c in p.items() if c}
            if len(p) > 256 or any(sum(e) > 6 or len(str(c)) > 70 for e,c in p.items()):
                raise ValueError("polynomial bound")
            return p
        def add(a,b,sign=1):
            r = a.copy()
            for e,c in b.items():
                r[e] = r.get(e,Q(0)) + sign*c
            return checked(r)
        def mul(a,b):
            r = {}
            for e,c in a.items():
                for f,d in b.items():
                    g = tuple(i+j for i,j in zip(e,f))
                    if sum(g) > 6:
                        raise ValueError("degree")
                    r[g] = r.get(g,Q(0)) + c*d
            return checked(r)
        def parse(a,depth=0):
            nonlocal nodes
            nodes += 1
            if nodes > 10000 or depth > 18 or type(a) is not list or not a:
                raise ValueError("AST bound")
            op = a[0]
            if op == "var" and len(a) == 2 and a[1] in names:
                return {tuple(int(x == a[1]) for x in names): Q(1)}
            if op == "const" and len(a) == 2:
                v = a[1]
                if type(v) not in (int,str) or len(str(v)) > 32 or not re.fullmatch(r"[+-]?\d+(?:/[1-9]\d*)?",str(v)):
                    raise ValueError("rational")
                return checked({zero:Q(v)})
            if op in ("add","sub","mul") and len(a) == 3:
                x,y = parse(a[1],depth+1),parse(a[2],depth+1)
                return mul(x,y) if op == "mul" else add(x,y,-1 if op == "sub" else 1)
            if op == "pow" and len(a) == 3 and type(a[2]) is int and 0 <= a[2] <= 4:
                b = parse(a[1],depth+1)
                if not b and a[2] == 0:
                    raise ValueError("zero to zero")
                r = {zero:Q(1)}
                for _ in range(a[2]):
                    r = mul(r,b)
                return r
            raise ValueError("unsupported AST")
        fs = []
        for f in field:
            p = parse(f)
            if len(p) > 128 or any(e[-1] != 1 for e in p):
                return None
            fs.append([[str(c),list(e[:-1])] for e,c in sorted(p.items())])
        degree = max(d for d in range(1,7) if math.comb(n+d,d) <= 250)
        return {"coordinate_order":coords[:],"constant_time_factor":param,
                "normalized_task":{"n":n,"degree":degree,"field":fs},
                "scope":"Original polynomial field equals the named constant time factor times the rational child field. First integrals transfer by multiplication; child stability does not transfer without a positive time factor. Child NHC certifies only its own rational input."}
    except (ValueError,KeyError,TypeError,IndexError,ArithmeticError,RecursionError):
        return None
