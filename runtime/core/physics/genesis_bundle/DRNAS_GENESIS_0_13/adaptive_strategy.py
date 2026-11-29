"""Untrusted candidate generator for GENESIS adaptive polynomial research.
All results require independent NHC certification. Uses a fixed finite portfolio.
"""
import argparse,json,time,itertools
from pathlib import Path
import sympy as s
from reasoning_engine import symbols,poly,box,enc,bernstein,prove,Budget


def quadratic_sos(p):
    # Exact completion of squares on z=(1,x1,...,xn).
    # This generator uses SymPy matrices; NHC reconstructs polynomial products.
    if p.total_degree()>2:return None
    x=p.gens;z=s.Matrix([1,*x]);n=len(z)
    M=s.zeros(n)
    for ex,c in p.terms():
        inds=[i+1 for i,d in enumerate(ex) for _ in range(d)]
        i,j=([0,0]+inds)[-2:]
        if i==j:M[i,j]+=c
        else:M[i,j]+=c/2;M[j,i]+=c/2
    out=[]
    for _ in range(n):
        if M==s.zeros(n):break
        if any(M[i,i]<0 for i in range(n)):return None
        i=next((i for i in range(n) if M[i,i]>0),None)
        if i is None:return None
        w=M[i,i];v=M[:,i]/w
        q=s.Poly((v.T*z)[0],*x)
        out.append([str(w),enc(q)])
        M=M-w*v*v.T
    if M!=s.zeros(n) or not out:return None
    return {'op':'sos','squares':out}


def candidate(t,method,seconds,steps):
    x=symbols(t['n']);p=poly(t['polynomial'],x);b=box(t['box'],len(x))
    if method=='even':
        return {'op':'even_monomials'} if all(c>=0 and all(i%2==0 for i in e) for e,c in p.terms()) else None
    if method=='bernstein':return {'op':'bernstein'} if bernstein(p,b)>=0 else None
    if method=='quadratic_sos':return quadratic_sos(p)
    if method=='factor_split':return prove(p,b,Budget(seconds,steps))
    raise ValueError('unknown method')

if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('method',choices=['even','bernstein','quadratic_sos','factor_split']);a.add_argument('task');a.add_argument('--seconds',type=float,required=True);a.add_argument('--steps',type=int,required=True);p=a.parse_args()
    try: print(json.dumps({'proof':candidate(json.loads(Path(p.task).read_text()),p.method,p.seconds,p.steps)}))
    except (TimeoutError,ValueError,TypeError,KeyError,ArithmeticError):print('{"proof":null}')
