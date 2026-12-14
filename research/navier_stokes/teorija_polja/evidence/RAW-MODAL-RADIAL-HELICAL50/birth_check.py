import json,numpy as np
from helical_audit import Grid,shape,split,ip,diag

g=Grid(32);u=shape(g,49253,0);p=Grid(64);v=g.pad(u,p);N=p.N(v);_,Nm=split(p,N);R=np.sqrt(p.s)[...,None]
slope=2*ip(R*Nm,Nm)
G=g.pad((g.mask[...,None]*np.ones_like(u)).astype(complex),p).real
slg=2*ip(R*Nm*G,Nm*G);out=[]
for dt in [.005,.0025,.00125]:
    w=g.rk(u,.005,dt);x=diag(g,w,.005)
    out.append(dict(dt=dt,P=x['P'],ratio=x['P']/dt,relative_error=abs(x['P']/dt-slg)/slg))
json.dump({'full_initial_slope':slope,'galerkin_initial_slope':slg,'small_step_replay':out},open('birth_check.json','w'),indent=2)
