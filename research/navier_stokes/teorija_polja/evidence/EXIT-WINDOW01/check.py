"""EXIT-WINDOW01: exact algebra and radial Fourier quadrature; no DNS."""
import json, math, sys
from fractions import Fraction as F
from random import Random
from scipy.integrate import quad

def main():
    rng=Random(2026121504); checks=0
    for _ in range(3000):
        x,y,a,b=[F(rng.randrange(1,100),rng.randrange(1,40)) for i in range(4)]
        assert (a*x*x+b*y*y)**2-4*a*b*x*x*y*y==(a*x*x-b*y*y)**2; checks+=1
        # Scaled sampled budget: if error^4 >= margin^4 at every node, integral cannot be smaller.
        w=[F(rng.randrange(1,20),rng.randrange(1,20)) for i in range(5)]
        m=[F(rng.randrange(0,20),rng.randrange(1,20)) for i in range(5)]
        z=[v+F(rng.randrange(0,20),rng.randrange(1,20)) for v in m]
        assert sum(q*v**4 for q,v in zip(w,z))>=sum(q*v**4 for q,v in zip(w,m)); checks+=1
        # Exact relative-energy toy budget with nonnegative piecewise-constant envelope growth.
        M=a; budget=F(0)
        for i in range(5):
            end=M+z[i]; budget+=(end*end-M*M)/2; M=end
        assert 2*budget==M*M-a*a; checks+=1
    rows=[]
    for scale in (.125,.5,1.,2.,8.):
        for kind in ('extremizer','gaussian','gaussian_curl'):
            if kind=='extremizer':
                phi=lambda r:1/(r*(1+(r/scale)**2)) if r else 0.
                avg1=avg2=1.
            else:
                phi=lambda r:r*math.exp(-.5*(r/scale)**2)
                avg1,avg2=(1.,1.) if kind=='gaussian' else (math.pi/4,2/3)
            # r=s/(1-s)*scale, integrates all R3 frequencies, not a periodic grid.
            def radial(power,p):
                def f(s):
                    if s==0 or s==1:return 0.
                    r=scale*s/(1-s)
                    return r**power*phi(r)**p*scale/(1-s)**2
                return quad(f,0,1,epsabs=1e-11,epsrel=1e-11,limit=300)[0]
            M=math.sqrt(4*math.pi*avg2*radial(2,2)); G=math.sqrt(4*math.pi*avg2*radial(4,2))
            X=4*math.pi*avg1*radial(1,1)/(2*math.pi)**1.5
            cap=math.sqrt(M*G/(2*math.pi)); ratio=X/cap
            assert ratio<=1+1e-10
            if kind=='extremizer':assert abs(ratio-1)<1e-10
            rows.append(dict(kind=kind,scale=scale,M=M,G=G,X=X,cap=cap,ratio=ratio))
    out=dict(exact_checks=checks,radial_cases=len(rows),max_extremizer_defect=max(abs(r['ratio']-1) for r in rows if r['kind']=='extremizer'),max_violation=max(0.,max(r['ratio']-1 for r in rows)),rows=rows,scope='rational algebra and full-space radial Fourier quadrature; no evolved NS trajectory; EXIT OPEN',global_R3='OPEN')
    with open(sys.argv[1] if len(sys.argv)>1 else 'result.json','w') as f:json.dump(out,f,indent=2,allow_nan=False)
    print(json.dumps({k:v for k,v in out.items() if k!='rows'},allow_nan=False))
if __name__=='__main__':main()
