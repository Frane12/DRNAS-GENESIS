"""DRNAS-MATH 0.3: bounded exact front-end for existing CORE/NHC routes."""
from fractions import Fraction as Q
from functools import reduce
from .audit import rat, vars_ok, add, mul, derivative, sparse, digest


def polynomial(expr, names):
    vars_ok(names)
    n=len(names); zero=(0,)*n; left=512
    one={zero:Q(1)}
    def checked(p):
        if len(p)>128 or any(sum(m)>4 or max(abs(c.numerator).bit_length(),c.denominator.bit_length())>256 for m,c in p.items()):
            raise ValueError('polynomial bounds')
        return {m:c for m,c in p.items() if c}
    def prod(a,b): return checked(mul(a,b))
    def power(a,k): return reduce(prod,[a]*k,one)
    def walk(a,depth=0):
        nonlocal left
        left-=1
        if left<0 or depth>24 or type(a) is not list or not a or type(a[0]) is not str:
            raise ValueError('expression syntax or budget')
        op=a[0]
        if op=='q' and len(a)==2: p={zero:rat(a[1])}
        elif op=='v' and len(a)==2 and a[1] in names:
            p={tuple(int(x==a[1]) for x in names):Q(1)}
        elif op in ('+','*') and 2<=len(a)<=65:
            seq=[walk(x,depth+1) for x in a[1:]]
            p=add(*seq) if op=='+' else reduce(prod,seq,one)
        elif op=='^' and len(a)==3 and type(a[2]) is int and 0<=a[2]<=4:
            p=power(walk(a[1],depth+1),a[2])
        elif op in ('D','I') and len(a)==3 and a[1] in names:
            i=names.index(a[1]); b=walk(a[2],depth+1)
            if op=='D': p=derivative(b,i)
            else: p={tuple(k+(j==i) for j,k in enumerate(m)):c/(m[i]+1) for m,c in b.items()}
        elif op=='sub' and len(a)==3 and type(a[2]) is dict and set(a[2])<=set(names):
            b=walk(a[1],depth+1)
            replacements=[walk(a[2][x],depth+1) if x in a[2] else {tuple(int(i==j) for j in range(n)):Q(1)} for i,x in enumerate(names)]
            p={}
            for m,c in b.items():
                term={zero:c}
                for r,k in zip(replacements,m): term=prod(term,power(r,k))
                p=checked(add(p,term))
        else: raise ValueError('unsupported expression')
        return checked(p)
    return walk(expr)


def translate(t):
    if type(t) is not dict: raise ValueError('math task object required')
    op=t.get('op')
    if op=='invariant':
        if set(t) not in ({'op','vars','field','degree'},{'op','vars','field','degree','candidate'}): raise ValueError('invariant schema')
        names=t['vars']; vars_ok(names); n=len(names); d=t['degree']
        if n<2 or type(d) is not int or not 1<=d<=4 or type(t['field']) is not list or len(t['field'])!=n: raise ValueError('invariant bounds')
        fields=[polynomial(x,names) for x in t['field']]
        if any(sum(m)>3 for p in fields for m in p): raise ValueError('native field degree exceeds three')
        inner={'kind':'ode','n':n,'degree':d,'field':[sparse(p) for p in fields]}
        if 'candidate' in t:
            p=polynomial(t['candidate'],names)
            if not any(sum(m) for m in p) or any(sum(m)>d for m in p): raise ValueError('nonconstant candidate within degree required')
            inner['candidate']=sparse(p)
        task={'kind':'genesis','engine':'invariant','task':inner}
        assumptions=['Autonomous rational polynomial ODE; identity in declared variables.']
    elif op in ('matrix_psd','matrix_pd'):
        if set(t)!={'op','matrix'}: raise ValueError('matrix schema')
        m=t['matrix']; n=len(m) if type(m) is list else 0
        if not 1<=n<=64 or any(type(row) is not list or len(row)!=n for row in m): raise ValueError('matrix bounds')
        m=[[rat(v) for v in row] for row in m]
        if any(m[i][j]!=m[j][i] for i in range(n) for j in range(i)): raise ValueError('symmetric matrix required')
        mode='psd' if op=='matrix_psd' else 'pd'
        task={'kind':'core','source_text':f'p op {mode} {n}\n'+''.join(' '.join(map(str,row))+'\n' for row in m)}
        assumptions=['Real symmetric matrix; exact rational entries.']
    else: raise ValueError('unsupported math task')
    return {'schema_version':'1.0','action':'execute','user_message':'DRNAS-MATH 0.3 '+op,'summary':'Exact translation to existing native proof route','assumptions':assumptions,'task':task}


def run(task, bridge, out, memory=None, seconds=60):
    proposal=translate(task)
    result=bridge.handle(proposal,out,memory,seconds)
    result['drnas_math']={'version':'0.3','input_sha256':digest(task),'translated_proposal':proposal,'scope':'Native receipt certifies translated task; front-end translation is separately tested.'}
    return result
