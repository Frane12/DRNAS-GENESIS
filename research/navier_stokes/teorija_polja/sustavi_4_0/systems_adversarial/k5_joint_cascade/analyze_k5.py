import json,sys,numpy as np
from scipy.integrate import simpson
from pathlib import Path

def trace(x):return np.trace(x,axis1=-2,axis2=-1)
def evaluate(f):
 d=json.load(open(f));r=d['rows'];t=np.array([v['t'] for v in r]);z=np.array([v['Z'] for v in r]);res={'spec':d['spec'],'last_t':float(t[-1]),'last_ratio':float(z[-1]/z[0]),'records':{},'intervals':{},'checks':{}}
 for j in (1,2):
  idx=np.flatnonzero(z>=2**j*z[0]);
  if len(idx):
   i=idx[0];res['records'][str(j)]=[float(t[i-1]),float(t[i]),float(z[i-1]/z[0]),float(z[i]/z[0])]
 for a,b in [(0,.275),(.275,.5),(0,.25),(.25,.5),(0,.5),(.05,.25),(.25,.35),(.35,.5)]:
  if t[-1]<b-1e-10:continue
  sl=(t>=a-1e-10)&(t<=b+1e-10);tt=t[sl];m=np.array([x['M'] for x in r])[sl];dM=m[-1]-m[0];v={'dM':trace(dM).tolist(),'dM_eigs':np.linalg.eigvalsh(dM).tolist(),'sectors':{}}
  for j,k in enumerate((4,8,12)):
   s=[x['sect'][j] for x in r];E=np.array([x['E'] for x in s])[sl];Z=np.array([x['Z'] for x in s])[sl];ER=np.array([x['ER'] for x in s])[sl];L=np.array([x['local'] for x in s])[sl];LR=np.array([x['local_rate'] for x in s])[sl];intER=simpson(ER,x=tt,axis=0);intLR=simpson(LR,x=tt,axis=0);deltaL=L[-1]-L[0];deltaE=E[-1]-E[0];
   # vector of 8 * 3 directional energy shares (kinetic). Starting zeros allowed, endpoint distance only.
   mass=np.diagonal(E,axis1=-2,axis2=-1)
   ma=mass[0]/mass[0].sum();mb=mass[-1]/mass[-1].sum();angle=float(np.arccos(np.clip(np.sum(np.sqrt(np.maximum(ma,0)*np.maximum(mb,0))),-1,1)))
   v['sectors'][str(k)]={'dE_high':float(trace(deltaE[1:]).sum()),'E_high_in_out':[float(trace(E[0,1:]).sum()),float(trace(E[-1,1:]).sum())], 'Z_high_in_out':[float(trace(Z[0,1:]).sum()),float(trace(Z[-1,1:]).sum())], 'advection_high':float(trace(intER[0,1:]).sum()),'viscosity_high':float(trace(intER[2,1:]).sum()),'adv_eig':np.linalg.eigvalsh(intER[0,1:].sum(0)).tolist(),'xyz_dE':float(trace(deltaE[-1])),'local_change':trace(deltaL).tolist(),'local_end':trace(L[-1]).tolist(),'local_int':trace(intLR).tolist(),'local_quadrature_defect':float(np.max(abs(deltaL-intLR))),'global_quadrature_defect':float(np.max(abs(deltaE-intER.sum(0)))),'joint_sector_component_angle':angle}
  res['intervals'][f'{a:g}:{b:g}']=v
 res['checks']={k:max(s[k] for x in r for s in x['sect']) for k in ('local_closure','local_rate_closure','global_E_rate_closure')};return res
if __name__=='__main__':print(json.dumps({Path(p).stem:evaluate(p) for p in sys.argv[1:]},indent=2))
