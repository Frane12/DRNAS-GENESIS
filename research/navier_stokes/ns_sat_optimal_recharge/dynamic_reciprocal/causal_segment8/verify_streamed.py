#!/usr/bin/env python3
"""Compare streamed implementation with the actual prior N224 solver on a random field."""
import importlib.util
from pathlib import Path
import numpy as np
from scipy import fft
from evolve_streamed import Grid,full_reconstruct

path=Path(__file__).parent.parent/"causal_segment7/evolve_bounded.py"
spec=importlib.util.spec_from_file_location("predecessor",path)
old=importlib.util.module_from_spec(spec);spec.loader.exec_module(old)
g=Grid(24);og=old.Grid(24,2)
rng=np.random.default_rng(42)
u=np.stack([g.fwd(rng.normal(size=(24,24,24))) for i in range(3)])
g.project(u)
f=og.rhs(u.copy());vv=u.copy();g.rhs_overwrite(vv)
err=np.max(abs(f-vv));assert err<2e-14,err
a=g.diag(u,vv);b=og.diag(u)
for k in ["E","Z","D","tail","cfl_speed","P","H","Jprime"]:
 assert abs(a[k]-b[k])<1e-13*max(1.,abs(b[k])),(k,a[k],b[k])
h=3e-5;k1=og.rhs(u);k2=og.rhs(u+.5*h*k1);k3=og.rhs(u+.5*h*k2);k4=og.rhs(u+h*k3)
expected=u+h/6*(k1+2*k2+2*k3+k4)
v=u.copy();g.rhs_overwrite(v);acc=v.copy();v*=.5*h;v+=u
for stage,weight,coef in (("stage2",2.,.5*h),("stage3",2.,h),("stage4",1.,None)):
 g.rhs_overwrite(v)
 if weight==2.:v*=2.;acc+=v;v*=.5
 else:acc+=v
 if coef is not None:v*=coef;v+=u
acc*=h/6;acc+=u
rkerr=np.max(abs(expected-acc));assert rkerr<2e-14,rkerr
full=full_reconstruct(u);ref=fft.fftn(fft.irfftn(u,s=(24,24,24),axes=(-3,-2,-1),norm="forward"),axes=(-3,-2,-1),norm="forward")
ferr=np.max(abs(full-ref));assert ferr<1e-14,ferr
print(dict(rhs_max_error=float(err),RK4_step_max_error=float(rkerr),full_fft_max_error=float(ferr),H_difference=a["H"]-b["H"],energy_tangent_residual=a["energy_tangent_residual"]))
