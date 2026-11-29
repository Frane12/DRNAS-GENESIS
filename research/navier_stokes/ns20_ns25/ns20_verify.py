import sympy as sp
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import csv
from pathlib import Path
import argparse

parser = argparse.ArgumentParser(description="NS20: conditional imposed-strain vortex verification")
parser.add_argument("--output", type=Path, default=Path("ns20_results.csv"))
args = parser.parse_args()
r,q,nu,a,G=sp.symbols('r q nu a G', positive=True)
qp=sp.symbols('qp', real=True)
w=G/(sp.pi*q)*sp.exp(-r*r/q)
v=G/(2*sp.pi*r)*(1-sp.exp(-r*r/q))
ur=-a*r/2
# axial vorticity PDE and azimuthal momentum PDE, checked independently
curl=sp.simplify(sp.diff(r*v,r)/r-w)
res_w=sp.factor(sp.diff(w,q)*qp+ur*sp.diff(w,r)-a*w-nu*(sp.diff(w,r,2)+sp.diff(w,r)/r))
res_v=sp.factor(sp.diff(v,q)*qp+ur*sp.diff(v,r)+ur*v/r-nu*(sp.diff(v,r,2)+sp.diff(v,r)/r-v/r**2))
assert curl==0
assert sp.simplify(res_w.subs(qp,4*nu-a*q))==0
assert sp.simplify(res_v.subs(qp,4*nu-a*q))==0
print('Vorticity residual factor:',res_w)
print('Swirl momentum residual factor:',res_v)
print('curl, vorticity PDE, azimuthal NS: PASS')
# q0=nu=1; same initial strain a=8
# fixed strain, smoothly released strain, singular imposed strain
cases={'constant':(lambda t:8.,2.), 'relaxing':(lambda t:8*np.exp(-2*t),2.),'singular':(lambda t:8/(1-t),.9999)}
rows=[]
for name,(strain,T) in cases.items():
  sol=solve_ivp(lambda t,y:[4-strain(t)*y[0]],(0,T),[1.],rtol=1e-11,atol=1e-13,dense_output=True,max_step=.005)
  sol2=solve_ivp(lambda t,y:[4-strain(t)*y[0]],(0,T),[1.],rtol=1e-9,atol=1e-11,dense_output=True,max_step=.01)
  assert sol.success and sol2.success
  times=np.linspace(0,T,1001)
  assert np.all(sol.sol(times)[0] > 0)
  err=np.max(np.abs(sol.sol(times)[0]-sol2.sol(times)[0]))
  assert err < 1e-7
  if name=='constant':
    exact=lambda t:.5+.5*np.exp(-8*t)
  elif name=='singular':
    exact=lambda t:4/7*(1-t)+3/7*(1-t)**8
  else: exact=None
  if exact is not None:
    err_exact=np.max(np.abs(sol.sol(times)[0]-exact(times)))
    assert err_exact<1e-8
  else: err_exact=None
  if name=='relaxing':
    f=lambda t:4-strain(t)*sol.sol(t)[0]
    tm=brentq(f,0,T); qm=sol.sol(tm)[0]; am=strain(tm)
    print('minimum:',tm,qm,np.sqrt(qm),1/qm,am,'qprime=',f(tm))
  print(name, 'refinement max |delta q|=',err,'exact error=',err_exact)
  for t in [0,.1,.2,.3,.5,.75,.9,.99,.999,.9999,1.,1.5,2.]:
    if t>T: continue
    qt=sol.sol(t)[0]
    rows.append((name,t,strain(t),qt,np.sqrt(qt),1/qt))
    print(f'{t:7.4f}: a={strain(t):12.6f} q={qt:12.8f} radius={np.sqrt(qt):10.6f} omega/omega0={1/qt:12.6f}')
args.output.parent.mkdir(parents=True, exist_ok=True)
with args.output.open('w',newline='') as f:
  wri=csv.writer(f);wri.writerow(['case','t','axial_strain','q_radius_squared','radius','relative_peak_vorticity']);wri.writerows(rows)
