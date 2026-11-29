"""Independent rational checks of the selected model's polynomial certificate.
Reconstructs the action from reported parameters rather than importing search.
Symbolic exact Hessian controls use SymPy, as did the generator's identity check.
"""
from fractions import Fraction as Q
from pathlib import Path
import json,itertools,copy
import sympy as sp
from audit_sturm import verify
from audit_proof_synthesis import normalize,add,times,power,scale,horner

def der(p):return normalize([i*p[i] for i in range(1,len(p))])
def ev(p,x):return horner(p,x,x)[0]
def check(d):
    m=d['selected'];r1,r2=map(Q,m['roots']);t,u=Q(m['t']),Q(m['u']);a=Q(m['a']);margin=Q(m['margin']);k=m['k']
    assert 0<r1<r2<1 and k in (0,1) and t>0 and u>0 and 0<margin<1 and a>0
    g=times(times([-r1,1],[-r2,1]),power([1,1],k));w=power(g,4);gp=der(g);gpp=der(gp)
    K=add(add(scale(power(g,2),4*t+u/2),scale(power(gp,2),11+4/t)),scale(power(gpp,2),1/(2*u)))
    C,C1,C2=(normalize(m[j]) for j in ('C','C1','C2'))
    assert normalize(m['g'])==g and normalize(m['w'])==w and normalize(m['K'])==K
    assert C[0]==C1[0]==0 and der(C)==C1 and der(C1)==C2==times(power(g,2),K)
    bs=list(map(Q,m['bounds']));assert len(bs)==5 and all(v>0 for v in bs)
    b0,b1,b2,c1,c2=bs;H=7*b0+Q(17,2)*b1+b2+2*c1+4*c2
    assert H==Q(m['H']) and 1-a*H>=margin
    assert len(d['certificates'])==10
    for j,(p,b) in enumerate(zip((w,der(w),der(der(w)),C1,C2),bs)):
        for i,sgn in enumerate((-1,1)):
            rec=d['certificates'][2*j+i];task={'kind':'scalar','interval':['-1','1'],'p':list(map(str,add([b],scale(p,sgn))))}
            assert rec['task']==task and verify(task,rec['certificate'])
    for r in (r1,r2):
        assert all(ev(p,r)==0 for p in (w,der(w),der(der(w)),C2)) and Q(1,2)+a*ev(C1,r)>0
    # Rigorously recompute ranking inside the recorded finite search table only.
    assert Q(m['score'])==max(Q(v['score']) for v in d['candidates'])
    return g,w,C,C1,C2

def exact_root_hessian(d,w,C,C1):
    # Differentiate the original action after substitution of a general field
    # polarization along a null covector; independent of the numpy Hessian.
    m=d['selected'];a=sp.Rational(m['a']);roots=list(map(sp.Rational,m['roots']));e=sp.Symbol('e');s=sp.Symbol('s');
    sq=lambda p:sum(sp.Rational(str(v))*s**i for i,v in enumerate(p))
    W,CC=sq(w),sq(C);eta=sp.diag(1,-1,-1,-1);count=0
    nulls=[sp.Matrix([1,*v]) for v in [(1,0,0),(-1,0,0),(0,1,0),(0,0,1),(sp.Rational(3,5),sp.Rational(4,5),0)]]
    for r in roots:
        # Rational, truly inhomogeneous background: x0^2-y1^2=r, D<0.
        x=sp.Matrix([(1+r)/2,0,0,0]);y=sp.Matrix([0,(1-r)/2,0,0]);assert (x.dot(x)+y.dot(y))<=1
        for n in nulls:
            for A,B in [(1,0),(0,1),(1,1),(2,-1)]:
                q=x+e*A*n;p=y+e*B*n;X=(q.T*eta*q)[0];Y=(p.T*eta*p)[0];Z=(q.T*eta*p)[0];S=X+Y;D=X*Y-Z*Z
                L=S/2+a*(CC.subs(s,S)-D*W.subs(s,S));assert sp.diff(L,e,2).subs(e,0)==0;count+=1
    return count

def main():
    d=json.loads(Path(__file__).with_name('results.json').read_text());g,w,C,C1,C2=check(d);n=exact_root_hessian(d,w,C,C1);negative=0
    for mutate in (lambda z:z['selected'].__setitem__('a','1'),lambda z:z['selected']['C2'].__setitem__(0,'0'),lambda z:z['certificates'][0]['certificate'].__setitem__('task_sha256','bad'),lambda z:z['selected']['roots'].__setitem__(0,'1/3')):
        z=copy.deepcopy(d);mutate(z)
        try:check(z)
        except (AssertionError,ValueError,KeyError):negative+=1
    assert negative==4
    print(json.dumps({'polynomial_bounds':10,'exact_null_root_controls':n,'tampered_rejected':negative,'status':'VERIFIED_BOUNDED_CONSTRUCTION'},indent=2))
if __name__=='__main__':main()
