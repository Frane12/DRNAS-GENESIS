"""Independent checks of Gram integrals (analytic parent and floating spatial quadrature)."""
from fractions import Fraction as Q
import gram38 as g
import numpy as np
import json
from pathlib import Path
D=g.datum;c=g.c
base=[D('.62',(0,0,1),(0,1,0)),D('.62',(1,0,0),(0,-1,0))]
for w in (Q(1),Q(6,5)):
    n=g.source_norm(base,w);d=1/w
    mass_lo=g.old.power_interval(c.PI_LO/2,Q(3,2))[0];mass_hi=g.old.power_interval(c.PI_HI/2,Q(3,2))[1]
    for key,poly in [('L2',2*d*d-Q(3,2)*d+Q(1,2)),('gradient',10*d*d-Q(13,2)*d+Q(5,2)),('tensor',2*d*d+Q(7,8))]:
        exponent={'L2':Q(15,2),'gradient':Q(17,2),'tensor':Q(13,2)}[key]
        v=g.multiply_interval((mass_lo,mass_hi),g.eneg(2*d));v=g.multiply_interval(v,g.old.power_interval(w,-exponent));v=tuple(x*Q('.62')**4*poly for x in v)
        z=n[key]['gram'][1][1];assert z[0]<=v[1] and v[0]<=z[1]
    lo,hi=g.velocity_norm(base,w);exact=g.multiply_interval((c.PI32_LO,c.PI32_HI),g.old.power_interval(w,-Q(5,2)));exact=tuple(2*Q('.62')**2*z for z in exact);assert lo<=exact[1] and exact[0]<=hi
# Independent floating physical quadrature on a box; not a certified tail bound.
data=[D('.45',(0,0,1),(0,1,0)),D('-.40',(Q(3,5),0,Q(4,5)),(0,-1,0)),D('.32',(0,1,0),(1,0,1)),D('.28',(Q(4,5),Q(3,5),0),(-1,0,0))]
res=[]
for n in (64,96):
    z,wt=np.polynomial.legendre.leggauss(n);z*=8;wt*=8
    X=np.stack(np.meshgrid(z,z,z,indexing='ij'),axis=-1);wt3=wt[:,None,None]*wt[None,:,None]*wt[None,None,:]
    U=np.zeros_like(X);G=np.zeros(X.shape[:-1]+(3,3))
    for A,axis,center in data:
        axis=np.array(axis,float);r=X-np.array(center,float);a=np.cross(axis,r);f=float(A)*np.exp(-np.sum(r*r,axis=-1)/2)
        J=np.cross(axis,np.eye(3)).T;U+=f[...,None]*a;G+=f[...,None,None]*(J-a[..., :,None]*r[...,None,:])
    F=np.einsum('...ij,...j->...i',G,U)
    norm=float(np.sqrt(np.sum(wt3*np.sum(F*F,axis=-1))))
    res.append(dict(n=n,L2=norm))
exact=float(g.source_norm(data,Q(1))['L2']['norm'][1]);assert abs(res[-1]['L2']-exact)<1e-10
out=dict(parent_diagonal_checks=6,parent_velocity_checks=2,quadrature=res,analytic_upper=exact,max_abs_difference=max(abs(x['L2']-exact) for x in res),scope='floating quadrature is independent numerical check only')
Path(__file__).with_name('audit38_results.json').write_text(json.dumps(out,indent=2));print(out)
