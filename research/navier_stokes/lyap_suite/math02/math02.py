"""Symbolic generator; all acceptance goes through the separate rational auditor."""
from audit import *
import sympy as S

def symexpr(a,x):
    op=a[0]
    if op=='q': return S.Rational(a[1])
    if op=='v': return x[a[1]]
    if op=='+': return sum(symexpr(v,x) for v in a[1:])
    if op=='*': return S.prod(symexpr(v,x) for v in a[1:])
    if op=='^': return symexpr(a[1],x)**a[2]
    raise ValueError('grammar')
def powers(n,d): return [m for m in itertools.product(range(d+1),repeat=n) if 0<sum(m)<=d]
def discover(task):
    names,_,d=parse(task); n=len(names); x=S.symbols(' '.join(names),seq=True); xs=dict(zip(names,x)); f=[symexpr(a,xs) for a in task['field']]
    def poly(z): return S.Poly(z,*x)
    def lie(z): return poly(sum(S.diff(z,y)*g for y,g in zip(x,f)))
    base=[S.prod(y**k for y,k in zip(x,m)) for m in powers(n,d)]
    cols=[lie(z).as_dict() for z in base]; rows=sorted(set().union(*(set(c) for c in cols)))
    def kernel(rows): return S.Matrix([[c.get(m,0) for c in cols] for m in rows]).nullspace() if rows else list(S.eye(len(base)).columnspace())
    def build(v): return S.expand(sum(z*c for z,c in zip(base,v)))
    def make(z):
        p={m:Q(str(c)) for m,c in poly(z).terms() if c}; lp={m:Q(str(c)) for m,c in lie(z).terms() if c}
        claim=classify(p,lp,n)
        if not claim:return None
        cert={'task_sha256':digest(task),'expr':encode_poly(p,names),'lie':sparse(lp),'claim':claim}
        return cert if verify(task,cert) else None
    invariants=[]; stable=[]; seen=set()
    def accept(z,expected):
        if z==0: return
        cert=make(z)
        if cert and (cert['claim']=='INVARIANT')==expected:
            key=digest(cert['expr'])
            if key not in seen: seen.add(key); (invariants if expected else stable).append(cert)
    for v in kernel(rows): accept(build(v),True)
    # Search a larger kernel: only cancel terms that cannot have fixed sign.
    # Requiring even nonnegative candidate monomials makes coercivity independently checkable.
    pp=powers(n,d); forbidden=[i for i,m in enumerate(pp) if any(k%2 for k in m)]
    mixed=[m for m in rows if any(k%2 for k in m)]
    mat=[[c.get(m,0) for c in cols] for m in mixed]+[[int(j==i) for j in range(len(base))] for i in forbidden]
    ks=S.Matrix(mat).nullspace() if mat else list(S.eye(len(base)).columnspace())
    # Bounded portfolio: basis and small sums/differences, not a complete decision procedure.
    vecs=ks[:12]; combinations=list(vecs)+[-v for v in vecs]
    if len(vecs)<=8:
        combinations += [sum((a*v for a,v in zip(co,vecs)),S.zeros(len(base),1)) for co in itertools.product((0,1),repeat=len(vecs)) if sum(co)>=2]
    for v in combinations:
        accept(build(v),False)
        if len(stable)>=8:break
    return {'status':'RESEARCH_ONLY','invariants':invariants,'lyapunov':stable,'global_regularity':'UNKNOWN','proof_memory':'NOT_STORED'}

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('task');a=p.parse_args()
    print(json.dumps(discover(json.load(open(a.task))),indent=2))
