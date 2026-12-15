"""Exact scalar algebra check, not a PDE/SAT certificate."""
from fractions import Fraction as Q
import random,json
r=random.Random(15122026); count=neg=0
for _ in range(12000):
    E=Q(r.randrange(1,100),r.randrange(1,50)); Y=Q(r.randrange(1,100),r.randrange(1,50)); nu=Q(r.randrange(1,100),r.randrange(1,50)); z=Q(r.randrange(0,100),r.randrange(1,50)); m=Q(r.randrange(0,100),r.randrange(1,50)); eta=Q(r.randrange(0,10),10); k=Q(r.randrange(-100,101),r.randrange(1,50)); ell=Q(r.randrange(0,100),r.randrange(1,50))
    # m=M/sqrt(Y), k=P_h/Y², x=X/Y²; abstract rational variables.
    p=m*z-ell; x=z*z+1/(2*E); b=p+k-nu*x; mu=(1-eta)*nu; ex=k-eta*nu*x
    cap=m*m/(4*mu)-mu/(2*E)+ex-mu*(z-m/(2*mu))**2
    assert cap-b==ell and b<=cap<=m*m/(4*mu)+max(ex,0)
    neg+=int(ex<0); count+=1
print(json.dumps({'exact_rational_cases':count,'negative_signed_excess':neg,'violations':0,'scope':'scalar identity only'}))
