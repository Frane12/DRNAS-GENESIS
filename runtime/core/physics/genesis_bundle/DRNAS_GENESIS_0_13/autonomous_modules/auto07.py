"""Bounded diagonal-V search, Gram proposals and exact weighted SOS construction."""
from fractions import Fraction as Q
from itertools import product, combinations
import sympy as S
import json, sys
from .audit07 import task, digest, verify

def enc(p):return [[str(c),list(m)] for m,c in sorted(p.items()) if c]
def poly(z,x):return {m:Q(str(c)) for m,c in S.Poly(z,*x).terms() if c}
def expr(p,x):return sum(S.Rational(c.numerator,c.denominator)*S.prod(y**k for y,k in zip(x,m)) for m,c in p.items())

def sos(p,n):
    # Restrict Gram basis to monomials whose squares occur with positive coefficient.
    # Each cross coefficient is assigned to one pair; try at most 32 allocations.
    p={m:c for m,c in p.items() if c}
    if not p:return []
    if any(c<0 for m,c in p.items() if all(k%2==0 for k in m)):return None
    basis=sorted(tuple(k//2 for k in m) for m,c in p.items() if c>0 and all(k%2==0 for k in m))
    l=len(basis)
    if not l or l>20:return None
    diag=[p[tuple(2*k for k in m)] for m in basis]
    pairs={}
    for i,j in combinations(range(l),2):
        m=tuple(a+b for a,b in zip(basis[i],basis[j]));pairs.setdefault(m,[]).append((i,j))
    cross=[(m,c) for m,c in p.items() if not all(k%2==0 for k in m)]
    if any(m not in pairs for m,c in cross):return None
    from itertools import islice
    for allocation in islice(product(*(pairs[m] for m,c in cross)),32):
        g=[[Q(0) for _ in basis] for _ in basis]
        for i,v in enumerate(diag):g[i][i]=v
        for (m,c),(i,j) in zip(cross,allocation):g[i][j]+=c/2;g[j][i]+=c/2
        # Exact Schur-complement factorization, no numerical eigenvalues.
        out=[]; ok=True
        for i in range(l):
            d=g[i][i]
            if d<0 or (d==0 and any(g[i][j] for j in range(i+1,l))):ok=False;break
            if d==0:continue
            sq={basis[i]:Q(1)}
            for j in range(i+1,l):
                if g[i][j]:sq[basis[j]]=g[i][j]/d
            out.append([str(d),enc(sq)])
            for j in range(i+1,l):
                for k in range(i+1,l):g[j][k]-=g[j][i]*g[i][k]/d
        if ok:return out
    return None

def discover(t,max_candidates=15000):
    n,field=task(t); x=S.symbols(' '.join(t['vars']),seq=True); f=[expr(p,x) for p in field]
    base=[tuple(k*(i==j) for j in range(n)) for k in (2,4,6) for i in range(n)]
    lie={m:poly(-sum(S.diff(S.prod(z**a for z,a in zip(x,m)),y)*g for y,g in zip(x,f)),x) for m in base}
    norm=base[:n]; weights=list(map(Q,('1','2','1/2','3','4','3/2','1/4','5','6','8','16','1/8')))
    # Try quadratic candidates, one or two higher pure powers. Normalize last quadratic coefficient to 1.
    supports=[tuple(norm)]+[tuple(norm)+z for k in (1,2) for z in combinations(base[n:],k)]
    # Interleave support sizes rather than exhausting all coefficient combinations for one support.
    tested=0; bounded=None
    for limit in (3,7,len(weights)):
        for supp in supports:
            free=[m for m in supp if m!=norm[-1]]
            for cs in product(weights[:limit],repeat=len(free)):
                if limit>3 and all(c in weights[:(3 if limit==7 else 7)] for c in cs):continue
                tested+=1
                if tested>max_candidates:return {'status':'CERTIFIED' if bounded else 'UNKNOWN','certificate':bounded,'tested':max_candidates}
                V=dict(zip(free,cs));V[norm[-1]]=Q(1)
                D={}
                for m,c in V.items():
                    for k,v in lie[m].items():D[k]=D.get(k,Q(0))+c*v
                D={m:c for m,c in D.items() if c}
                ev=min(V[m] for m in norm)/2
                pv=dict(V)
                for m in norm:pv[m]-=ev
                sv=sos(pv,n)
                if sv is None:continue
                for ed in (Q(1),Q(1,4),Q(1,16),Q(0)):
                    if bounded and not ed:continue
                    pd=dict(D)
                    for m in norm:pd[m]=pd.get(m,Q(0))-ed
                    sd=sos(pd,n)
                    if sd is None:continue
                    cert={'task_sha256':digest(t),'V':enc(V),'eps_V':str(ev),'eps_D':str(ed),'sos_V':sv,'sos_D':sd,'claim':'GLOBAL_ASYMPTOTIC_STABILITY' if ed else 'GLOBAL_BOUNDEDNESS'}
                    if not verify(t,cert):raise ArithmeticError('generator emitted invalid certificate')
                    if ed:return {'status':'CERTIFIED','certificate':cert,'tested':tested}
                    bounded=cert
                # Keep a valid boundedness proof but continue to seek strict decay.
    return {'status':'CERTIFIED' if bounded else 'UNKNOWN','certificate':bounded,'tested':tested}
if __name__=='__main__':
    t=json.load(open(sys.argv[1]));print(json.dumps(discover(t),indent=2))
