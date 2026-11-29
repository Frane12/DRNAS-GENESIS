"""Independent sparse Fraction verifier (no SymPy, no search engine import)."""
from fractions import Fraction as R
from math import prod
from invariant_domain import require,poly,rat
from gauge_domain import parse,matrix
from audit_noether import add,scale,mul,diff

def var(i,N):return {tuple(int(j==i) for j in range(N)):R(1)}
def lift(p,N):return {e+(0,)*(N-len(e)):v for e,v in p.items()}
def variation(L,n,g):
    # Separate coefficients of epsilon, epsilon_t, epsilon_x, epsilon_tt, epsilon_tx, epsilon_xx.
    N=3*n;d=[{} for _ in range(6 if n==4 else 1)]
    for h in range(3):
        for i in range(2):
            for j in range(2):
                a=g[i][j] if n==2 else ((-1 if i==0 else 1) if j==1-i else 0)
                if a:
                    d[0]=add(d[0],scale(mul(diff(L,h*n+i),var(h*n+j,N)),a))
                    if n==4 and h:d[h]=add(d[h],scale(mul(diff(L,h*n+i),var(j,N)),a))
    if n==4:
        for p,k in [(2,1),(3,2),(6,3),(7,4),(10,4),(11,5)]:d[k]=add(d[k],diff(L,p))
    return d

def jets(n,order):
    # Coordinate order matches first jets then tt,tx,xx,ttt,ttx,txx,xxx.
    return [(i,a-b,b) for a in range(order+1) for b in range(a+1) for i in range(n)]
def total(p,axis,n,order):
    J=jets(n,order);pos={e:i for i,e in enumerate(J)};N=len(J);out={}
    for k,(i,t,x) in enumerate(J):
        d=diff(p,k)
        if not d:continue
        target=(i,t+(axis==0),x+(axis==1));require(target in pos)
        out=add(out,mul(d,var(pos[target],N)))
    return out

def euler(L,n,order):
    N=len(jets(n,order));L=lift(L,N)
    return [add(diff(L,i),scale(total(diff(L,n+i),0,n,order),-1),scale(total(diff(L,2*n+i),1,n,order),-1)) for i in range(n)]
def scalar_currents(L,g):
    return [add(*(scale(mul(diff(L,h*2+i),var(j,6)),g[i][j]) for i in range(2) for j in range(2))) for h in (1,2)]
def noether(L,n,g,c):
    if n==2:
        j=[poly(p,6,4) for p in c['current']];require(len(j)==2 and j==scalar_currents(L,g))
        E=euler(L,n,2);N=len(jets(n,2))
        return not add(total(lift(j[0],N),0,n,2),total(lift(j[1],N),1,n,2),*(scale(mul(E[i],var(k,N)),g[i][k]) for i in range(2) for k in range(2)))
    # Noether II: -v E_u + u E_v - D_t E_At - D_x E_Ax = 0 (off-shell).
    E=euler(L,n,3);N=len(jets(n,3))
    return not add(scale(mul(var(1,N),E[0]),-1),mul(var(0,N),E[1]),scale(total(E[2],0,n,3),-1),scale(total(E[3],1,n,3),-1))

def verify(t,c):
    n,original,g,basis,anchors=parse(t);L=poly(c['lagrangian'],3*n,4)
    if not any(sum(e)>0 for e in L):return False
    m=matrix(c['generator']) if n==2 else None
    if n==4 and c['generator']!=[]:return False
    if g is not None and m!=g:return False
    if original is not None and L!=original:return False
    if basis is not None and (set(L)-set(basis) or any(L.get(basis[i],0)!=v for i,v in anchors.items())):return False
    d=variation(L,n,m)
    if c['status']=='VARIATIONAL_SYMMETRY_CERTIFIED':
        return not any(d) and noether(L,n,m,c)
    if t['mode']!='check' or c['status']!='VARIATIONAL_SYMMETRY_REFUTED':return False
    w=c['witness'];k=w['component'];pt=list(map(rat,w['point']));v=rat(w['value'])
    if type(k) is not int or not 0<=k<len(d) or len(pt)!=3*n or not v:return False
    return sum((a*prod(x**p for x,p in zip(pt,e)) for e,a in d[k].items()),R(0))==v
