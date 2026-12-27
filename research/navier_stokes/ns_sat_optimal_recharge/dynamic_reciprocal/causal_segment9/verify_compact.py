#!/usr/bin/env python3
"""Actual mapped implementation and lossless source/compact load tested against N320 predecessor."""
import importlib.util,tempfile
from pathlib import Path
import numpy as np
from scipy import fft
from compact_evolve import Compact,LAYOUT,NU

path=Path(__file__).parent.parent/"causal_segment8/evolve_streamed.py"
spec=importlib.util.spec_from_file_location("predecessor",path)
old=importlib.util.module_from_spec(spec);spec.loader.exec_module(old)
with tempfile.TemporaryDirectory() as td:
 root=Path(td);g=Compact(24,root/"mapped",1);og=old.Grid(24,2)
 rng=np.random.default_rng(42);u0=np.stack([fft.rfftn(rng.normal(size=(24,24,24)),norm="forward") for i in range(3)])
 og.project(u0)
 u=g.vector("u");u[:]=u0.reshape(3,-1)[:,g.flat];v=g.vector("v");v[:]=u;g.rhs_overwrite(v)
 f=u0.copy();og.rhs_overwrite(f);err=np.max(abs(f.reshape(3,-1)[:,g.flat]-v));assert err<2e-14,err
 for k in ("E","Z","D","tail","cfl_speed","H","Jprime"):
  d1=g.diag(u,v)[k];d2=og.diag(u0,f)[k];assert abs(d1-d2)<1e-13*max(1.,abs(d2)),(k,d1,d2)
 h=.00003;v[:]=u;g.rhs_overwrite(v);acc=g.vector("acc");acc[:]=v;v*=.5*h;v+=u
 for stage,weight,coef in (("stage2",2.,.5*h),("stage3",2.,h),("stage4",1.,None)):
  g.rhs_overwrite(v,(u,acc))
  if weight==2.:v*=2.;acc+=v;v*=.5
  else:acc+=v
  if coef is not None:v*=coef;v+=u
 acc*=h/6;acc+=u
 k1=f;k2=u0+.5*h*k1;og.rhs_overwrite(k2);k3=u0+.5*h*k2;og.rhs_overwrite(k3);k4=u0+h*k3;og.rhs_overwrite(k4)
 expected=u0+h/6*(k1+2*k2+2*k3+k4)
 rkerr=np.max(abs(expected.reshape(3,-1)[:,g.flat]-acc));assert rkerr<2e-14,rkerr
 g.save(root/"compact.npz",u,.1,0)
 np.savez_compressed(root/"full.npz",u=old.full_reconstruct(u0),t=.1,nu=NU,n=24,cut=g.cut)
 big=Compact(32,root/"large",1);keep=big.q<=g.cut*g.cut;assert np.array_equal(big.k[:,keep],g.k)
 x=big.vector("x");y=big.vector("y")
 assert big.load(root/"compact.npz",x)==.1 and big.load(root/"full.npz",y)==.1
 assert np.array_equal(x,y) and np.array_equal(x[:,keep],u) and not np.any(x[:,~keep])
 print(dict(rhs_max_error=float(err),RK4_step_max_error=float(rkerr),lossless_full_and_compact_padding=True,
            same_mode_count=g.size,bigger_mode_count=big.size))
