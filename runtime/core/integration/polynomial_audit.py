"""Independent exact polynomial Lie derivative audit for original typed ODEs.
No SymPy, evaluation of user text, memory promotion or physical claims.
Only the bounded scalar polynomial subset is supported.
"""
from fractions import Fraction as Q
import hashlib
import json
import re
import sys
from pathlib import Path

ZERO = (0,) * 7
TIME = (0, 0, 1, 0, 0, 0, 0)
MAX_TERMS = 256
MAX_DEGREE = 8

def require(condition):
    if not condition:
        raise ValueError("outside bounded polynomial audit domain")

def dimension(value):
    require(type(value) is list and len(value) in (3, 7)
            and all(type(x) is int and abs(x) <= 12 for x in value))
    return tuple(value) + (0,) * (7-len(value))

def units(a, b, sign=1):
    return tuple(x+sign*y for x,y in zip(a,b))

class PolynomialAudit:
    def __init__(self, task):
        variables = task["variables"]
        coords = task["coordinates"]
        require(type(variables) is dict and 1 <= len(variables) <= 16)
        require(all(type(k) is str and re.fullmatch(r"[A-Za-z][A-Za-z0-9_]{0,23}", k) for k in variables))
        self.names = sorted(variables)
        self.dims = {k:dimension(v) for k,v in variables.items()}
        require(type(coords) is list and 1 <= len(coords) <= 4
                and all(type(k) is str and k in variables for k in coords)
                and len(set(coords)) == len(coords))
        self.coords = coords
        self.zero = (0,) * len(self.names)
        self.nodes = 0
        self.operations = 0
        self.target = dimension(task["target_dimension"]) if "target_dimension" in task else None
        field = task["field"]
        require(type(field) is list and len(field) == len(coords))
        self.field = []
        for k, ast in zip(coords, field):
            p, d = self.parse(ast)
            require(d == units(self.dims[k], TIME, -1))
            self.field.append(p)

    def check(self, p):
        p = {e:c for e,c in p.items() if c}
        require(len(p) <= MAX_TERMS and all(sum(e) <= MAX_DEGREE and
                c.numerator.bit_length() <= 256 and c.denominator.bit_length() <= 256 for e,c in p.items()))
        return p

    def add(self, a, b, sign=1):
        p = a.copy()
        for e,c in b.items():
            p[e] = p.get(e,Q(0)) + sign*c
        return self.check(p)

    def mul(self, a, b):
        self.operations += len(a)*len(b)
        require(self.operations <= 200000)
        p = {}
        for e,c in a.items():
            for f,d in b.items():
                g = tuple(x+y for x,y in zip(e,f))
                require(sum(g) <= MAX_DEGREE)
                p[g] = p.get(g,Q(0)) + c*d
            require(len(p) <= 2*MAX_TERMS)
        return self.check(p)

    def parse(self, ast, depth=0):
        self.nodes += 1
        require(self.nodes <= 4096 and depth <= 18 and type(ast) is list and bool(ast))
        op = ast[0]
        if op == "var" and len(ast) == 2:
            k = ast[1]
            require(type(k) is str and k in self.dims)
            return {tuple(int(k==x) for x in self.names):Q(1)},self.dims[k]
        if op == "const" and len(ast) == 2:
            v = ast[1]
            require(type(v) in (int,str) and len(str(v)) <= 32 and
                    re.fullmatch(r"[+-]?\d+(?:/[1-9]\d*)?",str(v)))
            return self.check({self.zero:Q(v)}),ZERO
        if op in ("add","sub","mul") and len(ast) == 3:
            a,da = self.parse(ast[1],depth+1)
            b,db = self.parse(ast[2],depth+1)
            if op == "mul":
                return self.mul(a,b),units(da,db)
            require(da == db)
            return self.add(a,b,-1 if op=="sub" else 1),da
        if op == "pow" and len(ast) == 3:
            n = ast[2]
            require(type(n) is int and 0 <= n <= 4)
            p,d = self.parse(ast[1],depth+1)
            require(n != 0 or bool(p))
            a = {self.zero:Q(1)}
            for _ in range(n):
                a = self.mul(a,p)
            return a,tuple(n*x for x in d)
        raise ValueError("unsupported polynomial AST")

    def derivative(self,p,k):
        i = self.names.index(k)
        out = {}
        for e,c in p.items():
            if e[i]:
                f = list(e)
                f[i] -= 1
                out[tuple(f)] = c*e[i]
        return self.check(out)

    def candidate(self, ast):
        p,d = self.parse(ast)
        require(self.target is None or d == self.target)
        require(any(self.derivative(p,k) for k in self.coords))
        lie = {}
        for k,f in zip(self.coords,self.field):
            lie = self.add(lie,self.mul(self.derivative(p,k),f))
        terms = [[str(c),list(e)] for e,c in sorted(lie.items())]
        return {"status":"EXACT_IDENTITY" if not terms else "EXACT_NONIDENTITY",
                "dimension":list(d),"variable_order":self.names,"lie_terms":terms}

def audit(request, receipt):
    """Treat every candidate from the producer as untrusted; re-read original AST."""
    request_hash = hashlib.sha256(request).hexdigest()
    receipt_hash = hashlib.sha256(receipt).hexdigest()
    task = json.loads(request)["task"]
    data = json.loads(receipt)
    entries = data.get("invariant_candidates", [])
    require(type(entries) is list and len(entries) <= 30)
    results = []
    for entry in entries:
        ast = entry.get("ast") if isinstance(entry,dict) else None
        candidate_hash = hashlib.sha256(json.dumps(ast,sort_keys=True,separators=(",",":"),ensure_ascii=True).encode()).hexdigest()
        try:
            checked = PolynomialAudit(task).candidate(ast)
        except (ValueError,TypeError,KeyError,ArithmeticError,RecursionError):
            checked = {"status":"UNKNOWN","reason":"UNSUPPORTED_OR_LIMIT"}
        results.append({"candidate_sha256":candidate_hash,"ast":ast,**checked})
    return {"request_sha256":request_hash,"producer_receipt_sha256":receipt_hash,
            "scope":"original typed polynomial ODE; parameters held constant; local smooth solutions",
            "results":results,"physical_validation":False,"memory_write":"NOT_STORED"}

if __name__ == "__main__":
    print(json.dumps(audit(Path(sys.argv[1]).read_bytes(),Path(sys.argv[2]).read_bytes()),allow_nan=False))
