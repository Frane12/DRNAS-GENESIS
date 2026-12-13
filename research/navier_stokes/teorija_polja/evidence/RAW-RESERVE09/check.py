from fractions import Fraction as F
from random import Random
import json, math
rho=F(1,16)
old=F(31,32)
def clip(x): return max(F(0),min(F(1),x))
def weights(r,kind,donor):
    x=r*r
    w=clip((x-1)/3) if kind=='linear_x' else clip(r-1)**2
    u=F(x>=F(1,4)) if donor=='sharp' else clip((4*x-1)/3)
    return x,w,u
params={'linear_x':(F(19,8),F(6)), 'quadratic_r':(F(25,8),F(26,5))}
rng=Random(41609)
radii=[F(i,512) for i in range(1,1537)] + [F(1,2),F(1),F(5,4),F(2),F(4)]
point=mixtures=tangent=0
for kind,(d,c) in params.items():
    for donor in ['sharp','smooth']:
        for r in radii:
            x,w,u=weights(r,kind,donor)
            v=w-rho*u
            assert w==u*w
            assert 2*(x-d/2)*v>=c*u*(w-rho)**2
            point+=1
        for _ in range(1000):
            spec=[(F(rng.randint(1,3072),1024),F(rng.randint(1,100),101)) for _ in range(12)]
            rows=[(*weights(r,kind,donor),e) for r,e in spec]
            B=sum(u*e for x,w,u,e in rows)
            if B==0: continue
            Z=sum((w-rho*u)*e for x,w,u,e in rows)
            R=sum(2*(x-d/2)*(w-rho*u)*e for x,w,u,e in rows)
            q=sum(w*e for x,w,u,e in rows)/B
            var=sum(u*e*(w-q)**2 for x,w,u,e in rows)/B
            assert Z==B*(q-rho)
            assert R>=c*B*((q-rho)**2+var)
            assert R+(d-old)*Z==sum(2*(x-old/2)*(w-rho*u)*e for x,w,u,e in rows)
            mixtures+=1
            Bstar=B*(1+F(rng.randrange(100),100))
            if Z>=0:
                y=Z/Bstar
                a=y*F(rng.randrange(101),100)
                f=lambda z:d*z+c*z*z
                assert f(y)==f(a)+(d+2*c*a)*(y-a)+c*(y-a)**2
                assert R/Bstar>=c*y*y
                tangent+=1
        # sharpness of c in the active transition at r=2
        x,w,u=weights(F(2),kind,donor)
        assert 2*(x-d/2)*(w-rho*u)==c*u*(w-rho)**2
        # sign change implies no larger or smaller d is a pointwise nonnegative split
        # choose points on both sides of the crossing, arbitrarily close.
        for sign in [-1,1]:
            eps=F(1,1000)
            x=d/2+sign*eps/4
            if kind=='linear_x': w=(x-1)/3
            else:
                # rational radius close to 5/4, rather than an irrational sqrt
                r=F(5,4)+sign*eps/20
                x=r*r; w=(r-1)**2
            assert 2*(x-(d+sign*eps)/2)*(w-rho)<0
result={'pointwise_exact':point,'mixtures_exact':mixtures,'positive_tangent_exact':tangent,'seed':41609,'filters':{k:{'d':str(d),'c':str(c),'threshold':3/16*(-math.expm1(-float(d)))} for k,(d,c) in params.items()},'old_threshold':3/16*(-math.expm1(-float(old))),'offset_example':{'a':'1/16','d_a':'25/8','baseline':'11/64','threshold':1/8*(-math.expm1(-25/8))}}
print(json.dumps(result,indent=2,sort_keys=True))
