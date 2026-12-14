from fractions import Fraction as F
from random import Random

def coupled60(g,alpha0,m,nu,kappa,r0,r1,A,R):
    assert min(m,nu,kappa,r0,r1,A,R)>=0
    alpha=alpha0-kappa*nu
    beta=m+kappa*(g-alpha)
    force=max(0,beta)*A*A+r1*R+kappa*r0*A
    return alpha,force,beta

def check():
    rng=Random(601214)
    def q():return F(rng.randrange(0,200),rng.randrange(1,41))
    negative=0;zero=0
    for _ in range(6000):
        a,b=q(),q();A=a+q();R=b+q()+1
        g=q()-q();alpha0=q()-q();m,nu,k,r0,r1=q(),q()+F(1,100),q(),q(),q()
        alpha,force,beta=coupled60(g,alpha0,m,nu,k,r0,r1,A,R)
        ea=g*a*a-nu*b*b+r0*a
        eb=alpha0*b*b+m*a*a+r1*b
        assert eb+k*ea<=alpha*(b*b+k*a*a)+force
        negative+=beta<0
        alpha,force,beta=coupled60(g,alpha0,m,nu,F(0),r0,r1,A,R)
        assert alpha==alpha0 and force==m*A*A+r1*R and beta==m
        zero+=1
    print(dict(cases=6000,weighted_inequalities=6000,zero_weight_checks=zero,negative_beta=negative,failures=0,scope='abstract rational differential premises; no NS simulation'))
if __name__=='__main__':check()
