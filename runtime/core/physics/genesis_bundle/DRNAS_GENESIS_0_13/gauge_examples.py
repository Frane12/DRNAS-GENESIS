from itertools import combinations_with_replacement
from gauge_engine import coords,out
from fractions import Fraction as R
import sympy as S

def exponents(N,ids):return [ids.count(i) for i in range(N)]
def basis_local():
    # All quadratic matter / potential / derivative monomials in each direction,
    # and degree 3,4 monomials with one or two powers of A and two matter/jet factors.
    n=12; b=set()
    for A,ut,vt in [(2,4,5),(3,8,9)]:
        for ij in combinations_with_replacement([0,1,A,ut,vt],2):b.add(tuple(exponents(n,list(ij))))
        for ij in combinations_with_replacement([0,1,ut,vt],2):
            for k in (1,2):b.add(tuple(exponents(n,list(ij)+[A]*k)))
    for ij in combinations_with_replacement([6,7,10,11],2):b.add(tuple(exponents(n,list(ij))))
    for ij in combinations_with_replacement([0,1],4):b.add(tuple(exponents(n,list(ij))))
    return sorted(b)
def synth(k=1,space=True,maxwell=True):
    b=basis_local();a=[]
    def anchor(i,j,v):a.append([b.index(tuple(exponents(12,[i,j]))),str(v)])
    anchor(4,4,R(k,2));anchor(5,5,R(k,2))
    if space:anchor(8,8,R(-k,2));anchor(9,9,R(-k,2))
    if maxwell:anchor(7,7,R(1,2))
    return {'family':'u1','mode':'synthesize','basis':[list(e) for e in b],'anchors':a}
def check(L,n,g=None):
    t={'family':'scalar' if n==2 else 'u1','mode':'check','lagrangian':out(L,coords(n))}
    if n==2:t['generator']=g
    return t
if __name__=='__main__':
    import json
    u,v,A,B,p,q,At,Bt,r,s,Ax,Bx=coords(4)
    L=((p+A*v)**2+(q-A*u)**2-(r+B*v)**2-(s-B*u)**2+(Bt-Ax)**2)/2
    g=coords(2);u0,v0,p0,q0,r0,s0=g
    L0=(p0**2+q0**2-r0**2-s0**2)/2-(u0**2+v0**2)**2/4
    # nonorthogonal change of variables w=(u+v, 2v); exact coupled model
    L1=((p0+q0)**2+4*q0**2-(r0+s0)**2-4*s0**2)/2-((u0+v0)**2+4*v0**2)**2/4
    examples={'synthesize':synth(),'u1':check(L,4),'broken':check(L+A**2,4),'scalar':{'family':'scalar','mode':'discover','lagrangian':out(L0,g)},'coupled':{'family':'scalar','mode':'discover','lagrangian':out(L1,g)}}
    for name,t in examples.items():open('example_gauge_'+name+'.json','w').write(json.dumps(t,indent=2)+'\n')
