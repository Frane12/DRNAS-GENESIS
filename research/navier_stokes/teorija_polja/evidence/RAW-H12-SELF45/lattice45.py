"""Exact constants, projector identities and finite symmetric lattice checks. See DERIVATION.md for the infinite sum."""
from prop45 import CP,F,phase
import json
from pathlib import Path
from itertools import product
from collections import defaultdict
def dot(x,y):return sum(i*j for i,j in zip(x,y))
def P(k,m):
    r=dot(k,k)
    v=[F(dot(a,k),r) for a in m];q=dot(v,k)
    t=[x-F(y,r)*q for x,y in zip(v,k)]
    return [[x*w+y*z for y,w in zip(k,t)] for x,z in zip(k,t)]
def inner(m,n):return sum(dot(x,y) for x,y in zip(m,n))
def check():
    assert sum(F(3**j,__import__('math').factorial(j)) for j in range(10))>20
    assert (1+F(2,19))**3-1<1
    assert (1+F(1,20))/(1-F(1,20))**3<=F(5,4)
    err=F(1,6)+F(1,8)*(1+F(2,3)+F(2,9))
    assert err==F(29,72)
    assert (1+10*(4*err)/9)**2<8
    assert CP**2>=4*F(22,7)**2/135
    basis=[[[1,0,0],[0,-1,0],[0,0,0]],[[1,0,0],[0,1,0],[0,0,-2]]]
    for i,j in ((0,1),(0,2),(1,2)):
        basis.append([[int((u,v) in ((i,j),(j,i))) for u in range(3)] for v in range(3)])
    sums=defaultdict(lambda:[0,F(0)])
    for k in product(range(-10,11),repeat=3):
        q=dot(k,k)
        if q==0:continue
        sums[q][0]+=1;sums[q][1]+=F(k[0]**2*k[1]**2,q*q)
    block=[[F() for _ in basis] for _ in basis];mass=U=0;count=0
    for k in product(range(-3,4),repeat=3):
        q=dot(k,k)
        if q==0:continue
        count+=1
        w=F(1,(1+q)**3);mass+=w;U+=w*F(k[0]**2*k[1]**2,q*q)
        for i,m in enumerate(basis):
            proj=P(k,m)
            assert P(k,proj)==proj and inner(proj,m)==inner(proj,proj)
            for j,t in enumerate(basis):block[i][j]+=w*inner(proj,t)
    for i,m in enumerate(basis):
        for j,t in enumerate(basis):
            assert block[i][j]==inner(m,t)*(6*U if i<2 else F(2,3)*mass-4*U)
    samples={}
    for lam in (1,2,4,8,16,32):
        diag=sum(6*u/(lam**2+q)**3 for q,(g,u) in sums.items())
        off=sum((F(2,3)*g-4*u)/(lam**2+q)**3 for q,(g,u) in sums.items())
        # Machin interval as in TRANSFER41. The finite check uses its lower endpoint.
        pi_lower=16*phase.atan_inv(5)[0]-4*phase.atan_inv(239)[1]
        test=pi_lower**2/(10*lam**3)+4*err/lam**6
        assert max(diag,off)<test
        samples[lam]=dict(diagonal=float(diag),off_diagonal=float(off),test=float(test))
    return dict(projected_modes=count,tests=count*5,finite_modes=sum(g for g,u in sums.values()),
                samples=samples,heat_defect=str(err),CP=str(CP))
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    result=check()
    print('PROJECTORS',result['tests'],result['finite_modes'])
    Path(__file__).with_name('lattice.json').write_text(json.dumps(result,indent=2)+'\n')
