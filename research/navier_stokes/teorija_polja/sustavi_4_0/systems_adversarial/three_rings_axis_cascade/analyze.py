import json,sys,numpy as np
from scipy.integrate import simpson
from pathlib import Path

def evaluate(path):
 obj=json.loads(Path(path).read_text());rr=obj['rows'];t=np.array([r['t'] for r in rr]);ans={'N':obj['N'],'c':obj['c'],'dt':obj['dt'],'nparticles':obj['nz']*obj['nr']*obj['nt'],'T':float(t[-1]),'max_tail':max(r['tail'] for r in rr)}
 def get(k):return np.array([r[k] for r in rr]);
 for name,a,b in [('initial_braking',.4,1),('cross_recovery',1,1.4),('full_decoherence',.4,2.1)]:
  if t[-1]<b-1e-8:continue
  sl=(t>=a-1e-8)&(t<=b+1e-8);ts=t[sl];r0,r1=np.array(rr,dtype=object)[sl][[0,-1]];v={}
  for j,kap in enumerate((3,6)):
   data=[r['sectors'][j] for r in rr];P=np.array([d['local_parts'] for d in data]);R=np.array([d['local_rates'] for d in data]);E=np.array([d['E_tensor'] for d in data]);rates=np.array([d['rates'] for d in data]);high=E[:,1:].sum(1);hr=rates[:,:,1:].sum(2);deltaP=P[sl][-1]-P[sl][0];deltaE=high[sl][-1]-high[sl][0];IR=simpson(R[sl],x=ts,axis=0);IE=simpson(hr[sl],x=ts,axis=0);v[str(kap)]={'local_parts_initial':np.trace(P[sl][0],axis1=-2,axis2=-1).tolist(),'local_parts_final':np.trace(P[sl][-1],axis1=-2,axis2=-1).tolist(),'local_delta':np.trace(deltaP,axis1=-2,axis2=-1).tolist(),'local_integrated':np.trace(IR,axis1=-2,axis2=-1).tolist(),'local_quad_err':float(np.max(abs(deltaP-IR))),'Ehi_delta':float(np.trace(deltaE)),'Ehi_rates':np.trace(IE,axis1=-2,axis2=-1).tolist(),'Ehi_quad_err':float(np.max(abs(deltaE-IE.sum(0)))),'Ehi_adv_eigs':np.linalg.eigvalsh(IE[0]).tolist()}
  A=get('amp');O=get('rot');v['material']={'M_initial':r0['M'],'M_final':r1['M'],'eig_initial':r0['eig'],'eig_final':r1['eig'],'fixed_initial':r0['fixed_eig'],'fixed_final':r1['fixed_eig'],'dG_diag':np.diag(np.array(r1['G'])-np.array(r0['G'])).tolist(),'amplitude_integrals':np.diagonal(simpson(A[sl],x=ts,axis=0),axis1=-2,axis2=-1).tolist(),'orientation_integrals':np.diagonal(simpson(O[sl],x=ts,axis=0),axis1=-2,axis2=-1).tolist(),'orientation_length':float(simpson(get('orientation_speed')[sl],x=ts)),'pressure_Pprime_integral':float(simpson(get('pressure_Pprime')[sl],x=ts)),'E_initial':r0['E'],'E_final':r1['E']};ans[name]=v
 ans['max_local_closure']=max(d['local_closure'] for r in rr for d in r['sectors']);ans['max_local_rate_closure']=max(d['rate_closure'] for r in rr for d in r['sectors']);return ans
if __name__=='__main__':
 ans={Path(p).stem:evaluate(p) for p in sys.argv[1:]}; print(json.dumps(ans,indent=2))
