"""Independent exact auditor: component selection, graph matching and Gram principal minors."""
from itertools import combinations,permutations
from math import prod
from mass_domain import parse
from audit_spectrum import residual,yukawa
from nhc import digest,canonical

# independent representation description, no use of generator or REP.
D={'s':(0,1),'l':(0,2),'c':(1,1),'q':(1,2),'cb':(-1,1),'qb':(-1,2)}
def graph(t):
    rows,h,w,ys=parse(t);s=t['spectrum_task']
    if any(residual(s,rows).values()):raise ValueError('inconsistent spectrum')
    ee={tuple(e) for e in yukawa(s,rows)}
    if t['mode']=='sample' and set(ys)!=ee:raise ValueError('coupling mismatch')
    # construct all individual components then connect only via verified Yukawa rules
    left=[(i,k,D[r][0],z+k*h) for i,(r,z) in enumerate(rows) if D[r][1]==2 for k in (-1,1)]
    right=[(i,-D[r][0],-z) for i,(r,z) in enumerate(rows) if D[r][1]==1]
    keys=sorted({(c,q) for i,k,c,q in left}|{(c,q) for j,c,q in right})
    blocks=[]
    for c,q in keys:
        rr=[[i,k] for i,k,a,b in left if (a,b)==(c,q)];cc=[j for j,a,b in right if (a,b)==(c,q)]
        adj=[[int((min(i,j),max(i,j),k) in ee) for j in cc] for i,k in rr]
        # Exact maximal matching by DP on occupied columns, independent of complete-block shortcut.
        masks={0}
        for row in adj:masks|={m|(1<<j) for m in masks for j,v in enumerate(row) if v and not (m>>j)&1}
        rank=max(m.bit_count() for m in masks)
        if any(not v for row in adj for v in row):raise ValueError('unexpected unsupported coupling pattern')
        blocks.append((c,q,rr,cc,rank,adj))
    N=sum((3 if c else 1)*d for r,z in rows for c,d in [D[r]])
    return blocks,w,N,ys

def determinant(A):
    n=len(A);s=0
    for p in permutations(range(n)):
        sign=(-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
        s+=sign*prod(A[i][p[i]] for i in range(n))
    return s

def gram_poly(Y,n):
    # Coefficients = signed sums of principal minors. Independent of Faddeev-LeVerrier.
    G=[[sum(row[i]*row[j] for row in Y) for j in range(n)] for i in range(n)]
    return [(-1)**k*sum(determinant([[G[i][j] for j in ix] for i in ix]) for ix in combinations(range(n),k)) for k in range(n+1)]

def verify(t,c):
    if c['task_sha256']!=digest(t):return False
    blocks,w,N,ys=graph(t)
    if c['status']=='FULL_MASS_OBSTRUCTED':
        if t['mode']!='generic' or not t['require_full_mass']:return False
        a,b,side,count,neighbors=c['witness']
        for x,y,rr,cc,r,adj in blocks:
            if (x,y)==(a,b):
                # Full side of complete bipartite block has too few partners.
                return (count,neighbors)==((len(rr),len(cc)) if side==1 else (len(cc),len(rr))) and count>neighbors
        return False
    expected=[];generic=actual=0
    for a,b,rr,cc,r,adj in blocks:
        mult=3 if a else 1;generic+=mult*r
        z={'sector':[a,b],'rows':rr,'columns':cc,'generic_rank':r}
        if t['mode']=='sample':
            Y=[[ys[min(i,j),max(i,j),k] for j in cc] for i,k in rr];p=gram_poly(Y,len(cc))
            r2=max(i for i,x in enumerate(p) if x);actual+=mult*r2
            z.update(matrix=Y,gram_polynomial=[str(x) for x in p],sample_rank=r2)
        expected.append(z)
    status='MASS_STRUCTURE_CERTIFIED' if t['mode']=='generic' else 'MASS_SPECTRUM_CERTIFIED'
    result={'task_sha256':digest(t),'status':status,'vev_squared':str(w),'higgs_mass_squared':-2*t['m2'],'unbroken_dimension':1,'weyl_components':N,'generic_massless':N-2*generic,'sample_massless':N-2*actual if t['mode']=='sample' else -1,'blocks':expected}
    return canonical(c)==canonical(result)
