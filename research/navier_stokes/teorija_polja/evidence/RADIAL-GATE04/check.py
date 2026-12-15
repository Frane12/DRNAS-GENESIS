"""Continuous radial capacity: exact algebra and R3 Fourier quadrature, not DNS."""
from fractions import Fraction as F
import json, math, random
from pathlib import Path
import numpy as np
from scipy.integrate import quad

def main():
    rng=random.Random(41604); count=0
    for _ in range(3000):
        # Scale a to one, R**5=6. Candidate density above a is 2M r**4.
        s=F(rng.randrange(1000,1431),1000)
        poly=(s-1)**2*(s**4+2*s**3+3*s**2+4*s+5)
        assert 5-s*(6-s**5)==poly and poly>=0; count+=1
        m=F(rng.randrange(1000,1431),1000); r=m+F(rng.randrange(0,200),1000)
        # x(6-x^5) is decreasing for x>=1, including the algebraic extension.
        assert m*(6-m**5)>=r*(6-r**5); count+=1
        l=F(rng.randrange(1,1000),1000); h=l+F(rng.randrange(1,1000),1000)
        q=lambda x:min(x,1)**3
        assert q(l)<=q(h); count+=1
        # Pointwise tangent inequality for square roots, encoded with y=sqrt(e/e*).
        y=F(rng.randrange(0,1000),100)
        assert (1+y*y)/2-y==(y-1)**2/2; count+=1
    c=3/math.sqrt(2)*6**(-.4); C=15*math.pi**2/c**2
    a=6**(-.2); rows=[]
    # Independent angular quadrature for the directional strain extremizer.
    z,w=np.polynomial.legendre.leggauss(12); phi=np.arange(24)*2*math.pi/24
    n=np.stack(np.broadcast_arrays(np.sqrt(1-z[:,None]**2)*np.cos(phi),np.sqrt(1-z[:,None]**2)*np.sin(phi),z[:,None]),axis=-1)
    Bs=[np.diag([1,-1,0])/math.sqrt(2),np.array([[0,1,0],[1,0,0],[0,0,0]])/math.sqrt(2),np.diag([1,1,-2])/math.sqrt(6)]
    for B in Bs:
        v=n@B; t=v-(v*n).sum(axis=-1,keepdims=True)*n
        angular=float(np.sum(w[:,None]*(t*t).sum(axis=-1))*2*math.pi/24)
        for m in (.01,.1,.4,.65,a,.8,.9,.99):
            # R=1, M=1; q is the marginal dual slope r^2/sqrt(e*).
            if m<a:
                dens=lambda r:2/r**2 if r<a else 2*r**4/a**6
                ref=math.sqrt(2)*(3*a*a-m*m)/2
            else:
                dens=lambda r:10*r**4/(m*(1-m**5))
                ref=math.sqrt((2/m)*(1-m**5)/5)
            points=[a] if m<a else None
            rad=quad(lambda r:r*r*math.sqrt(dens(r)),m,1,points=points,epsabs=1e-12,epsrel=1e-12)[0]
            # Full angular projection of solenoidal Fourier data at x=0.
            strain=rad*math.sqrt(angular)/(2*math.pi)**1.5
            cap=ref/(math.sqrt(10)*math.pi)
            defect=abs(strain/cap-1)
            tail=quad(dens,m,1,points=points,epsabs=1e-11,epsrel=1e-12)[0]
            tail_defect=abs(tail*m/2-1)
            assert max(defect,tail_defect)<2e-10
            rows.append(dict(m=m,strain_ratio=strain/cap,tail_defect=tail_defect,defect=defect,angular_defect=abs(angular/(4*math.pi/5)-1)))
    # Different feasible radial densities, e(r)=c*r**p. Max of r*tail(r)
    # occurs at r=(p+2)^(-1/(p+1)), unless cutoff m is larger.
    controls=[]
    for p in (0,1,2,4,8,12):
        for m in (.05,.4,.8):
            s=max(m,(p+2)**(-1/(p+1)))
            amp=2*(p+1)/(s*(1-s**(p+1)))
            objective=quad(lambda r:r*r*math.sqrt(amp*r**p),m,1,epsabs=1e-12)[0]
            ref=math.sqrt(2)*(3*a*a-m*m)/2 if m<a else math.sqrt((2/m)*(1-m**5)/5)
            assert objective<=ref*(1+1e-12)
            controls.append(dict(p=p,m=m,ratio=objective/ref))
    result=dict(scope='exact scalar checks and R3 radial/angular Fourier quadrature; no DNS',rational_checks=count,extremizer_panels=len(rows),alternative_panels=len(controls),max_relative_defect=max(max(r['defect'],r['tail_defect'],r['angular_defect']) for r in rows),max_alternative_ratio=max(r['ratio'] for r in controls),c=c,C=C,old_C=5e6*math.pi**2/412923,rows=rows,controls=controls,global_R3='OPEN')
    Path(__file__).with_name('result.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print('RADIAL_GATE_FINAL',json.dumps({k:v for k,v in result.items() if k not in ('rows','controls')}))
if __name__=='__main__':main()
