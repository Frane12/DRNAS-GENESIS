"""Independent exact structural tests on actual hash-pinned weights and
zero-mode large-radius countertest from the prepared DRNAS B.21 analysis.
No author modules are imported; no interval PDE or PSD certificate claimed."""
import json,sys,hashlib,collections
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
p=Path(sys.argv[1] if len(sys.argv)>1 else '/tmp/abmeta/count/weight_functions.json')
raw=p.read_bytes();assert hashlib.sha256(raw).hexdigest()=='58daad3faaa4b5d716bf272d92141c695ce79dce62fb8571780ce865c21fa5a9'
w=json.loads(raw);f=lambda x:float.fromhex(x) if isinstance(x,str) else float(x)
arr=lambda x:np.asarray([f(a) for a in x],dtype=np.float64)
mat=lambda x:np.asarray([[f(a) for a in row] for row in x],dtype=np.float64)
zt,zx=arr(w['ZT']),arr(w['ZX']);assert zt[0]==0 and zt[-1]==1 and zx[0]==-1 and zx[-1]==1 and np.all(np.diff(zt)>0) and np.all(np.diff(zx)>0) and np.array_equal(zx,-zx[::-1]) and np.any(zx==0)
assert len(w['pieces'])==len(w['lev'])==1 and w['lev'][0]==78
for key in ('t0','t1','t2','t3','t4','th2','w0','c_mu','c','L0','thR','vpR','tstar'):assert np.isfinite(f(w[key])) and f(w[key])>0
assert f(w['c'])<1 and f(w['c_mu'])<1 and f(w['thR'])>=f(w['c'])
checks={};tot=0
for name,g,smooth,exp,signed in [(f'{fam}/{key}',g,2,0,fam=='vp') for fam in ('th','vp') for key,g in w[fam].items()]+[(key,w['pieces'][0][key],0,e,False) for key,e in [('eps',1),('mu',2)]]:
 C=mat(g['C']);KT,KX=arr(g['KT']),arr(g['KX']);d=g['d'];assert g['e1']==exp and C.shape==(len(KT)-d-1,len(KX)-d-1) and np.isfinite(C).all()
 for K,left in [(KT,0.),(KX,-1.)]:
  assert (np.diff(K)>=0).all() and (K[:d+1]==left).all() and (K[-d-1:]==1).all();assert max(collections.Counter(K[d+1:-d-1]).values(),default=0)<=d-smooth
 assert np.array_equal(KX,-KX[::-1]);assert signed or np.min(C)>=0
 if smooth==0:assert np.all(C[0]==C[0,0])
 else:
  t=f(w['tstar']);assert np.any(KT==t);flat=np.count_nonzero(KT[:C.shape[0]]<t);assert np.all(C[:flat]==C[0,0])
 if name.startswith('th/'):assert np.min(C)>=f(w['c'])
 checks[name]={'coefficients':int(C.size),'min':float(C.min()),'max':float(C.max()),'outer_trace_control_min':float(C[-1].min()),'outer_trace_control_max':float(C[-1].max())};tot+=C.size
for fam in ('th','vp'):
 for key,g in w[fam].items():
  a,b=key.split(',');assert np.array_equal(mat(g['C']),mat(w[fam][b+','+a]['C'])[:,::-1]);
zeroD=mat(w['th']['0,0']['C']);zeroZ=mat(w['vp']['0,0']['C']);assert np.all(zeroD==f(w['thR'])) and np.all(zeroZ==f(w['vpR'])) and np.all(zeroZ==.25)
for key,e in {'th1':0,'rho':0,'lb':-1,'DD':1}.items():
 s=w['pieces'][0][key];C=mat(s['c']);assert s['e']==e and C.shape==(len(zt)-1,len(zx)-1) and np.isfinite(C).all() and np.min(C)>0
# Exact leading normalized coefficient for the DRNAS broad solenoidal trial.
# Int|grad v_R|^2=(63/8)*pi^(3/2)*R. For zero mode D and Z are constant,
# hence both Hessian-cost terms vanish identically, not merely asymptotically.
a=Q(63,8)*(Q(1,4)-Q(3,50)*Q(39,50));af=Q(63,8)*(Q(1,4)-Q(4,25)*Q(39,50));assert a>0 and af>0
out={'sha256':hashlib.sha256(raw).hexdigest(),'spline_count':len(checks),'spline_coefficients':int(tot),'weight_structure':'PASS','weight_form_c':f(w['c']),'zero_class_D_constant':float(zeroD[0,0]),'zero_class_Z_constant':float(zeroZ[0,0]),'zero_class_Hessian_exact_zero':True,'DRNAS_broad_trial_leading_coefficient_target':str(a),'DRNAS_broad_trial_leading_coefficient_form':str(af),'zero_mode_countertest':'No obstruction from prepared nonconstant angular trace mechanism on the actual class00 weights. Not a proof of B.21.','splines':checks}
print(json.dumps(out,indent=2));Path('/tmp/abdeliver/ab_weight_trace_audit.json').write_text(json.dumps(out,indent=2))
