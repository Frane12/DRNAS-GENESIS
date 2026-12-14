"""Scalar regression, not a proof of PDE premises or universal continuation."""
from fractions import Fraction as F
from random import Random
import json

def weights(R):
    clip=lambda v:min(F(1),max(F(0),v))
    x=R*R
    return clip((4*x-1)/3),clip((x-1)/3),clip((x/4-1)/3)

def check():
    rng=Random(641203); n=0
    for _ in range(3000):
        rad=[F(rng.randrange(0,601),100) for _ in range(8)]
        E=[F(rng.randrange(0,31),17) for _ in rad]
        floor=F(rng.randrange(1,31),1000)
        z=[weights(R) for R in rad]
        B,A,C=[sum(e*v[j] for e,v in zip(E,z)) for j in range(3)]
        M=B+floor;r=A/M;s=C/(A+floor/2);w=A/(A+floor/2);d=s*(1-w);P=r*s
        assert 0<=P<=w<=1 and w+d<=1;n+=2
        root=F(1) if P==0 else 1+3*P/d if P<=d else 4+12*(P-d)/w
        def G(R):
            U,W,H=weights(R);return w*H+d*W-P*U
        gg=[G(R) for R in rad]
        assert 1<=root<=16;n+=1
        for i,R in enumerate(rad):
            assert abs(gg[i])<=1 and (R*R-root)*gg[i]>=0;n+=2
            R2=F(rng.randrange(0,801),100)
            assert abs(gg[i]-G(R2))<=F(8,3)*abs(R-R2);n+=1
            assert G(F(0))==0 and G(F(4))==G(F(8));n+=2
        assert sum(e*g for e,g in zip(E,gg))==P*(floor+(1-w)*M);n+=1
        power=[F(rng.randrange(-40,41),31) for _ in rad]
        Bp,Ap,Cp=[sum(v[j]*f for f,v in zip(power,z)) for j in range(3)]
        dr=(Ap-r*Bp)/M;ds=(Cp-s*Ap)/(A+floor/2)
        assert dr*s+ds*r==sum(g*f for g,f in zip(gg,power))/M;n+=1
        # Viscous decomposition, dimensionless x=|xi|^2/K^2.
        D=2*sum(R*R*e*g for R,e,g in zip(rad,E,gg))/M
        gap=2*sum((R*R-root)*e*g for R,e,g in zip(rad,E,gg))/M
        assert D==gap+2*root*P*(floor/M+1-w) and gap>=0;n+=2
    return dict(checks=n,failures=0,scope='exact scalar regression for joint multiplier; no PDE or universal H bound')
if __name__=='__main__':print(json.dumps(check(),indent=2))
