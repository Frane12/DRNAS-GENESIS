import numpy as np
from scipy import fft
from fourier import Grid
from lifecycle import packet,diagnostics as old
from stream_b import diagnostics as new
g=Grid(20,.00265);h=packet(g,1);M=0.
with fft.set_workers(1):
 for t in (0.,.04):
  a,b=old(g,h,M,None,t),new(g,h,M,None,t)
  diff={k:abs(a[k]-b[k]) for k in a}
  assert max(diff.values())<2e-10,diff
  print(t,max(diff.values()))
  for j in range(10):
   dt=.004;k1=g.rhs(h);k2=g.rhs(h+dt*k1/2);k3=g.rhs(h+dt*k2/2);k4=g.rhs(h+dt*k3)
   h+=dt/6*(k1+2*k2+2*k3+k4)
