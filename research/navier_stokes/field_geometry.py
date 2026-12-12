"""Exact strain/stress geometry for filtered incompressible flow.

This checks local rational tensors and creates an affine Core campaign in a
fixed strain eigenframe. It is not a continuum regularity certificate.
"""
from fractions import Fraction as F
from itertools import combinations
import argparse
import json


def matrix(value):
    if not isinstance(value, (list, tuple)) or len(value) != 3:
        raise ValueError("Expected 3x3 matrix")
    if any(not isinstance(row, (list, tuple)) or len(row) != 3 for row in value):
        raise ValueError("Expected 3x3 matrix")
    if any(type(x) not in (int, str, F) for row in value for x in row):
        raise ValueError("Use exact rational entries")
    m = [[F(x) for x in row] for row in value]
    if any(m[i][j] != m[j][i] for i in range(3) for j in range(3)):
        raise ValueError("Tensor must be symmetric")
    return m


def trace(m):
    return sum(m[i][i] for i in range(3))


def psd(m):
    # All principal minors, not only leading minors, are necessary and sufficient.
    if any(m[i][i] < 0 for i in range(3)):
        return False
    if any(m[i][i]*m[j][j] < m[i][j]**2 for i,j in combinations(range(3),2)):
        return False
    a,b,c = m[0]
    _,d,e = m[1]
    _,_,f = m[2]
    return a*d*f + 2*b*c*e - a*e*e - d*c*c - f*b*b >= 0


def shift(m, scalar, sign):
    return [[sign*m[i][j] + (scalar if i == j else 0)
             for j in range(3)] for i in range(3)]


def audit(strain, stress, lo, hi):
    s,t = matrix(strain), matrix(stress)
    if type(lo) not in (int,str,F) or type(hi) not in (int,str,F):
        raise ValueError("Use exact rational eigenvalue bounds")
    lo,hi = F(lo), F(hi)
    if trace(s) != 0 or not psd(t):
        raise ValueError("Need trace-free strain and PSD stress")
    if lo > hi or not psd(shift(s,-lo,1)) or not psd(shift(s,hi,-1)):
        raise ValueError("Invalid certified strain eigenvalue interval")
    tr = trace(t)
    flux = -sum(s[i][j]*t[i][j] for i in range(3) for j in range(3))
    lower,upper = -hi*tr,-lo*tr
    if not lower <= flux <= upper:
        raise AssertionError("Exact trace pairing bound failed")
    return {"scope":"local rational tensors; no PDE realization implied",
            "stress_trace":str(tr),"flux":str(flux),"lower":str(lower),
            "upper":str(upper),"continuum_R3":"UNKNOWN"}


def row(a,sense="<="):
    return {"a":{k:v for k,v in a.items() if v},"sense":sense,"b":0}


def proposal(eigenvalues=(-2,-1,3)):
    if (len(eigenvalues) != 3 or any(type(x) is not int or abs(x)>1000
                                     for x in eigenvalues)
            or sum(eigenvalues) != 0 or not any(eigenvalues)):
        raise ValueError("Use a nonzero trace-free integer eigenvalue triple, magnitude <= 1000")
    lo,hi = min(eigenvalues),max(eigenvalues)
    directions = ["r0","r1","r2"]
    premises = [row({r:-1}) for r in directions]
    premises += [row({"m":1, **{r:-1 for r in directions}},"="),
                 row({"pi":1, **dict(zip(directions,eigenvalues))},"=")]
    def node(name,a):
        return {"id":name,"after":{},"conclusion":row(a)}
    nodes = [
        node("strain_upper",{"pi":1,"m":lo}),
        node("strain_lower",{"pi":-1,"m":-hi}),
        node("always_forward",{"pi":-1}),
        node("always_backward",{"pi":1}),
        {"id":"time_space_gate","after":{"strain_upper":"IMPLICATION_PROVED",
                                        "strain_lower":"IMPLICATION_PROVED"},
         "question":"Ogradi prostorno-vremenski integral tr(tau) puta spektralni radijus S, uniformno u skali; kontroliraj tlak i prostorni transport zasebno."},
        {"id":"alignment_dynamics","after":{"always_forward":"IMPLICATION_REFUTED",
                                           "always_backward":"IMPLICATION_REFUTED"},
         "question":"Iz PDE-a izvedi evoluciju relativne orijentacije naprezanja i deformacije. Algebra ne dokazuje da su svi dopušteni tenzori ostvarivi na istoj NS putanji."}
    ]
    return {"schema_version":"1.0","action":"execute",
            "user_message":"DRNAS geometrija polja: naprezanje i deformacija.",
            "summary":"Egzaktne ograde lokalnog prijenosa i kontrole njegova znaka.",
            "assumptions":["Nenegativan normaliziran prostorni filtar daje PSD kovarijancu tau.",
                           "U fiksnoj svojstvenoj bazi S, r_i su nenegativne dijagonalne komponente tau; m je trag, pi=-tau:S.",
                           "Ovo nije prostorno-vremenska ograda niti dokaz ostvarivosti tenzora u NS."],
            "task":{"kind":"research_campaign",
                    "objective":"Razdvojiti oštru geometrijsku ogradu i nedostajuću dinamiku poravnanja.",
                    "premises":premises,"obligations":nodes}}


def self_test():
    s=[[-2,0,0],[0,-1,0],[0,0,3]]
    for i,flux in enumerate((2,1,-3)):
        t=[[int(j==k==i) for k in range(3)] for j in range(3)]
        assert audit(s,t,-2,3)["flux"] == str(flux)
    assert audit(s,[[1,0,0],[0,1,0],[0,0,1]],-2,3)["flux"]=="0"
    # Off-diagonal rational PSD rank-one tensor in a non-diagonal strain frame.
    s2=[[0,1,0],[1,0,0],[0,0,0]]
    assert audit(s2,[[1,1,0],[1,1,0],[0,0,0]],-1,1)["flux"]=="-2"
    assert audit(s2,[[1,-1,0],[-1,1,0],[0,0,0]],-1,1)["flux"]=="2"
    for bad in ([[1,2,0],[2,1,0],[0,0,1]], [[0,0,0],[0,-1,0],[0,0,1]]):
        try:
            audit(s,bad,-2,3)
        except ValueError:
            pass
        else:
            raise AssertionError("Indefinite stress accepted")
    try:
        audit(s,[[1,0,0],[0,1,0],[0,0,1]],-1,3)
    except ValueError:
        pass
    else:
        raise AssertionError("False spectral bound accepted")
    # Independent exact scalar controls for several distinct spectra.
    for eig in ((-2,-1,3),(-4,2,2),(-1,0,1)):
        task=proposal(eig)["task"]
        rows=task["premises"]
        nodes={n["id"]:n for n in task["obligations"]}
        for r in ((1,0,0),(0,1,0),(0,0,1),(2,3,5)):
            point={"r0":r[0],"r1":r[1],"r2":r[2],
                   "m":sum(r),"pi":-sum(a*b for a,b in zip(eig,r))}
            def value(row):
                return sum(a*point[k] for k,a in row["a"].items())
            assert all(value(p)==0 if p["sense"]=="=" else value(p)<=0 for p in rows)
            assert all(value(nodes[n]["conclusion"])<=0 for n in ("strain_upper","strain_lower"))
            if point["pi"]<0:
                assert value(nodes["always_forward"]["conclusion"])>0
            if point["pi"]>0:
                assert value(nodes["always_backward"]["conclusion"])>0
    return {"status":"PASS","scope":"exact algebra controls only"}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test",action="store_true")
    parser.add_argument("--eigenvalues",type=int,nargs=3,default=(-2,-1,3))
    args=parser.parse_args()
    print(json.dumps(self_test() if args.self_test else proposal(args.eigenvalues),
                     ensure_ascii=False,indent=2))


if __name__=="__main__":
    main()
