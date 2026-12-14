"""CROSS-DUAL38: exact algebra and scoped native affine implications."""
from fractions import Fraction as F
import random,json,sys
from pathlib import Path
def mm(a,b): return [[sum(a[i][k]*b[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
def tr(a): return sum(a[i][i] for i in range(3))
def plus(a,b): return [[a[i][j]+b[i][j] for j in range(3)] for i in range(3)]
def norm2(a): return sum(v*v for r in a for v in r)
def cube(a): return tr(mm(mm(a,a),a))
def row(a,sense="<="): return {"a":a,"sense":sense,"b":0}
tests=[
("signed_cell",[row({"P":1,"A":-1,"R":-1}),row({"A":1,"C":1}),row({"R":1,"C":-1,"D":1})],row({"P":1,"D":1}),"IMPLICATION_PROVED"),
("missing_tube",[row({"P":1,"A":-1,"R":-1}),row({"A":1,"C":1})],row({"P":1,"D":1}),"IMPLICATION_REFUTED"),
("half_capacity",[row({"P":1,"A":-1,"R":-1}),row({"A":4,"B":-1}),row({"R":4,"B":-1})],row({"P":2,"B":-1}),"IMPLICATION_PROVED"),
("missing_center_bound",[row({"P":1,"A":-1,"R":-1}),row({"R":4,"B":-1})],row({"P":2,"B":-1}),"IMPLICATION_REFUTED"),
("h2_budget",[row({"J":1,"Y":1,"I":-1,"W":-1}),row({"Y":-1}),row({"I":1,"B":-1}),row({"W":1,"C":-1})],row({"J":1,"B":-1,"C":-1}),"IMPLICATION_PROVED"),
("missing_energy_sign",[row({"J":1,"Y":1,"I":-1,"W":-1}),row({"I":1,"B":-1}),row({"W":1,"C":-1})],row({"J":1,"B":-1,"C":-1}),"IMPLICATION_REFUTED"),
("two_reference_residual",[row({"F":1,"V":-1,"C":-1}),row({"V":1,"B":-1}),row({"C":1,"D":-1})],row({"F":1,"B":-1,"D":-1}),"IMPLICATION_PROVED"),
("unbounded_cross_term",[row({"F":1,"V":-1,"C":-1}),row({"V":1,"B":-1})],row({"F":1,"B":-1,"D":-1}),"IMPLICATION_REFUTED"),
]
def exact():
    rng=random.Random(381)
    def sym():
        a,b,c,d,e=[rng.randint(-30,30) for _ in range(5)]
        return [[a,b,c],[b,d,e],[c,e,-a-d]]
    def add(a,b): return tuple(x+y for x,y in zip(a,b))
    def neg(a): return tuple(-x for x in a)
    for _ in range(10000):
        a,b=sym(),sym(); a2=mm(a,a); b2=mm(b,b)
        assert 2*tr(mm(a2,a2))==norm2(a)**2
        assert 6*tr(mm(a2,b))**2<=norm2(a)**2*norm2(b)
        assert 6*tr(mm(a,b2))**2<=norm2(a)*norm2(b)**2
        assert cube(plus(a,b))==cube(a)+3*tr(mm(a2,b))+3*tr(mm(a,b2))+cube(b)
        assert 6*cube(a)**2<=norm2(a)**3
        # exact quartic optimization remainder
        nu=F(rng.randint(1,10),10); aa=F(rng.randint(0,100),10)
        q=F(rng.randint(0,100),10); m=3*aa/(4*nu)
        assert nu*(q-m)**2*(q*q+2*m*q/3+m*m/3)==27*aa**4/(256*nu**3)-aa*q**3+nu*q**4
        # independently generated arbitrary bilinear map, not a PDE solver
        coef=[[[rng.randint(-4,4) for k in range(3)] for j in range(3)] for i in range(3)]
        def N(u,v): return tuple(sum(coef[i][j][k]*u[j]*v[k] for j in range(3) for k in range(3)) for i in range(3))
        v,c=[tuple(rng.randint(-8,8) for j in range(3)) for i in range(2)]
        w=add(v,c)
        assert add(N(v,v),neg(N(w,w)))==neg(add(add(N(v,c),N(c,v)),N(c,c)))
    return {"matrix_and_bilinear_fixtures":10000,"scope":"exact algebra, not a PDE proof"}
def main():
    out=Path("cross_dual38_exact.json")
    if "--native" not in sys.argv:
        r=exact();out.write_text(json.dumps(r,indent=2));print(r);return
    from integration.controller import Controller
    from integration.runtime import Budget
    results={}
    for name,prem,con,expected in tests:
        receipt=Controller(Path("cross_dual38_state")/name).run({"kind":"ns_lemma","premises":prem,"conclusion":con},Budget(600))
        actual=receipt.get("ns_lemma",{}).get("outcome")
        results[name]={"actual":actual,"expected":expected,"receipt":receipt}
        Path("cross_dual38_native.json").write_text(json.dumps(results,indent=2))
        print("CROSS_DUAL38_NATIVE",name,actual,flush=True)
        assert actual==expected and not receipt.get("physical_validation"),receipt
if __name__=="__main__": main()
