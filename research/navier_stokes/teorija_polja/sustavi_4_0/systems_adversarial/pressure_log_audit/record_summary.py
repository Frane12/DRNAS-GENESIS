"""Re-evaluate complete record integrals, signed pressure work and positive Lambda."""
import json
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
here=Path(__file__).resolve().parent
nu=.0008;d=269/300;ell=219/6725
out={}
for n in ('B','half','C','shift'):
    a=np.genfromtxt(here/(n+'.csv'),names=True,delimiter=',')
    geom=np.genfromtxt(here/(n+'_geometry.csv'),names=True,delimiter=',')
    records=json.loads((here/(n+'.json')).read_text())['records']
    t=a['t'];spl={k:CubicSpline(t,a[k]) for k in ('Z','J','G','chi','Phi','v2')}
    star=CubicSpline(t,geom['chi_star'])
    signed=CubicSpline(t,a['J']-d*nu*a['v2']-ell*nu*a['G'])
    output=[]
    for r in records:
        lo,hi=r['start'],r['end'];R=a['Z'][0]*2**r['j']
        z=float(spl['Z'].integrate(lo,hi));jt=float(spl['J'].integrate(lo,hi))
        roots=[float(x) for x in signed.roots(extrapolate=False) if lo<x<hi]
        endpoints=[lo,*roots,hi]
        plus=sum(float(spl['chi'].integrate(x,y)) for x,y in zip(endpoints,endpoints[1:]) if signed((x+y)/2)>0)
        plus_star=sum(float(star.integrate(x,y)) for x,y in zip(endpoints,endpoints[1:]) if signed((x+y)/2)>0)
        row=dict(j=r['j'],X=float(R*z/nu**3),J_signed_over_nu2_R=jt/(nu**2*R),
                 chi_all_over_nu3_R=float(spl['chi'].integrate(lo,hi)/(nu**3*R)),
                 chi_star_all_over_nu3_R=float(star.integrate(lo,hi)/(nu**3*R)),
                 chi_Lambda_over_nu3_R=float(plus/(nu**3*R)),Lambda_roots=len(roots),
                 chi_star_Lambda_over_nu3_R=float(plus_star/(nu**3*R)),
                 Phi_over_nu2_R_start=float(spl['Phi'](lo)/(nu**2*R)),
                 Phi_over_nu2_R_end=float(spl['Phi'](hi)/(nu**2*R)))
        output.append(row)
    out[n]=output
(here/'record_summary.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out['C'],indent=2))
