"""Direct full-state comparison of original native RK and passive augmented RK."""
from run_passive import *
from evolve import library as base_library
folder=Path('invariance');folder.mkdir(exist_ok=True)
for n in (32,48):
 g=dns.Mesh([n]*3,[1.]*3);a,meta=dns.load_ic(WORST/'ic/opt09.npz',g);u,x=initial(g,a,np.array(meta['marker']),8);v=np.vstack([u,g.curl(a),g.curl(a)]);y=x.copy();l0=np.zeros(3);l1=np.zeros(3)
 orig=base_library(folder);extra=library(folder);b0=orig.create_grid(n,1.,1e-4,2);b1=extra.create_grid(n,1.,1e-4,2)
 try:
  for i in range(3):
   j0=orig.advance(b0,u.ctypes.data,x.ctypes.data,len(x),.025,.01,.55,l0.ctypes.data);j1=extra.passive_advance(b1,v.ctypes.data,y.ctypes.data,len(y),.025,.01,.55,l1.ctypes.data,6)
   eu=fnorm(u-v[:4]);ex=fnorm(x-y);el=fnorm(l0-l1);print(n,i,j0,j1,eu,ex,el,flush=True);assert j0==j1 and max(eu,ex,el)<1e-11
 finally:orig.drop_grid(b0);extra.drop_grid(b1)
