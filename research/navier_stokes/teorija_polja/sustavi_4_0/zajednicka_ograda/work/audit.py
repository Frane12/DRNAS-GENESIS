"""Independent recomputation from raw saved Fourier fields and dense native-time ledger.
Crosschecks C via the alternative forward endpoint expression, J via C split,
and trapezoid-vs-Simpson action, negative parts and remaining budget.
"""
import numpy as np, json, glob, csv, pathlib, sys
from scipy.integrate import simpson
from scipy import fft
from itertools import combinations
def load(base):
 F=np.load(base+'_fields.npz'); h=np.load(base+'_history.npz')
 return F,h
def budget(base, st, M):
 F,h=load(base); n=int(F['n']); nu=float(F['nu'])
 t=h['t']; hist=h['hist']; ids=F['state_index'].tolist(); s,c,b=st; lo,hi=M
 a,x,d=[F['u'][ids.index(i)] for i in st]
 q=fft.fftfreq(n,1/n); r=fft.rfftfreq(n,1/n)
 lam0=q[:,None,None]**2+q[None,:,None]**2+r[None,None,:]**2
 rad=np.sqrt(lam0); bins=np.ceil(rad-1e-10).astype(int); wt=np.full_like(rad,2); wt[:,:,0]=wt[:,:,-1]=1; nb=hist.shape[-1]
 def shell(x):return np.bincount(bins.ravel(),weights=(wt*x).ravel(),minlength=nb)
 def C(a,b,T):
  g=np.exp(-nu*lam0*T); den=-np.expm1(-2*nu*lam0*T); inv=np.divide(1,den,out=np.zeros_like(den),where=den>0)
  Aa=np.sum(abs(a)**2,axis=0); Bb=np.sum(abs(b)**2,axis=0)
  # forward alternative, different ordering from original code
  C=2*nu*shell(lam0*(np.sum(abs(b-g*a)**2,axis=0)*inv-(Bb-Aa)))
  return C
 cs=C(a,d,t[b]-t[s]); js=C(a,x,t[c]-t[s])+C(x,d,t[b]-t[c])-cs
 sub=hist[s:b+1]; tt=t[s:b+1]
 AA=np.trapezoid(sub[:,3],tt,axis=0); V=2*nu*np.trapezoid(np.maximum(-sub[:,2],0),tt,axis=0)
 AA2=simpson(sub[:,3],x=tt,axis=0); V2=2*nu*simpson(np.maximum(-sub[:,2],0),x=tt,axis=0)
 act=AA.sum(); low=np.arange(lo); sel=(V[low]>cs[low]); select=low[sel]; select=select[select>0]; middle=np.arange(lo,hi+1); others=np.setdiff1d(np.arange(nb),np.r_[select,middle])
 J=float(js[middle].sum()); excess=float(np.maximum(V[1:lo]-cs[1:lo],0).sum()); lhs=cs.sum()+J+excess
 psi=np.where(tt<=t[c],(tt-t[s])/(t[c]-t[s]),(t[b]-tt)/(t[b]-t[c]))
 Y=sub[:,5,middle].sum(axis=1); rr=sub[:,3,middle].sum(axis=1)
 ix=c-s; W=(np.trapezoid(Y[ix:],tt[ix:])/(t[b]-t[c])-np.trapezoid(Y[:ix+1],tt[:ix+1])/(t[c]-t[s])+np.trapezoid(psi*rr,tt))/(nu*hist[c,0].sum())
 out=dict(base=base, times=t[[s,c,b]].tolist(), M=f'{lo-1}<|k|<={hi}', Z=hist[[s,c,b],0].sum(axis=1).tolist(), A=act,C=cs.sum(),J=J, excess=excess, lhs=lhs,gap=act-lhs,rho=J/act,LHS_A=lhs/act,W_M_normalized=W,
   split_gap=[float((AA[middle]-cs[middle]-js[middle]).sum()),float((AA[select]-V[select]).sum()),float((AA[others]-cs[others]).sum())],active_B=[dict(shell=int(k),C=float(cs[k]),two_nu_V=float(V[k]),two_nu_V_simpson=float(V2[k]),excess=float(V[k]-cs[k])) for k in select if V[k]-cs[k]>1e-12],A_simpson=AA2.sum(),lhs_simpson=cs.sum()+J+np.maximum(V2[1:lo]-cs[1:lo],0).sum())
 return out
def main():
 results=[]; summaries=[]
 for name in sorted(glob.glob('out/*.json')):
  r=json.load(open(name)); base=name[:-5]; F,h=load(base); ts=h['t']; hist=h['hist']; ids=F['state_index'].tolist(); n=r['n']
  a=np.genfromtxt(base+'_scan.csv',delimiter=',',names=True)
  group=r['windows']; worst=np.argmax(a['lhs']/a['A']); best=a[worst]; ix=np.argmax(np.minimum(a['excess']/a['A'],a['rho']))
  def run(row,label):
   x=budget(base,[int(row[k]) for k in ('s','c','b')],[int(row[k]) for k in ('shell_lo','shell_hi')]); x['type']=label; results.append(x)
  run(best,'tightest')
  if a[ix]['excess']>1e-8*a[ix]['A']:run(a[ix],'both_active')
  if len(r['hit_indices'])==2:
   for lo,hi in [(2,8),(3,8),(5,8)]:
    x=budget(base,[0,*r['hit_indices']],[lo,hi]); x['type']='record_pair'; results.append(x)
  if r['case']=='witness' and r['T']==24:
   x=budget(base,[ids[0],ids[1],ids[-1]],[3,8]); x['type']='same_active_control'; results.append(x)
  # quadrature comparison on every window's whole action, and every lower shell
  # The discrepancy is diagnostic rather than certified error.
  max_ar=0; max_vr=0
  for w in group:
   s,b=w['s'],w['b']; t=ts[s:b+1]; hh=hist[s:b+1]
   a1=np.trapezoid(hh[:,3],t,axis=0).sum(); a2=simpson(hh[:,3],x=t,axis=0).sum()
   v1=2*r['nu']*np.trapezoid(np.maximum(-hh[:,2],0),t,axis=0); v2=2*r['nu']*simpson(np.maximum(-hh[:,2],0),x=t,axis=0)
   max_ar=max(max_ar,abs(a1-a2)/a1);max_vr=max(max_vr,np.sum(abs(v1-v2))/a1)
  summaries.append(dict(case=r['case'],n=n,dt=r['dt'],nu=r['nu'],T=r['T'],steps=r['steps'],n_fields=len(ids),windows=len(group),checks=len(a),violations=int(np.sum(a['gap']<0)),variant8_violations=int(np.sum(a['lhs8']>a['A'])),variant8_stronger=int(np.sum(a['lhs8']>a['lhs']+1e-12*a['A'])),max_LHS_A=float(np.max(a['lhs']/a['A'])),max_rho=float(np.max(a['rho'])),active=int(np.sum(a['excess']>1e-6*a['A'])),both=int(np.sum((a['excess']>1e-6*a['A'])&(a['rho']>1e-6))),max_excess_fraction=float(np.max(a['excess']/a['A'])),max_action_quad_diff_rel=max_ar,max_V_quad_diff_rel=max_vr,max_energy_defect=max(w['energy_defect'] for w in group),max_action_defect=max(w['action_defect'] for w in group),max_J_identity=max(w['Jerr'] for w in group),Zmax_ratio=r['Zmax']/r['Z0'],Zfinal_ratio=r['Zfinal']/r['Z0'],hits=r['hits'],**r['checks']))
 with open('audit_cases.json','w') as f:json.dump(results,f,indent=2)
 with open('summary.json','w') as f:json.dump(summaries,f,indent=2)
 with open('summary.csv','w') as f:
  w=csv.DictWriter(f,fieldnames=summaries[0].keys());w.writeheader();w.writerows(summaries)
 print('total',sum(r['checks'] for r in summaries),'violations',sum(r['violations'] for r in summaries),'both',sum(r['both'] for r in summaries),'variant8',sum(r['variant8_violations'] for r in summaries), 'variant8_stronger',sum(r['variant8_stronger'] for r in summaries))
 for r in summaries:print(r['case'],r['n'],r['dt'],r['checks'],r['max_LHS_A'],r['both'],r['max_action_quad_diff_rel'],r['max_V_quad_diff_rel'])
 for x in results:
  if x['type'] in ['same_active_control','record_pair']:print(x['base'],x['type'],x['M'],x['A'],x['C'],x['excess'],x['J'],x['gap'],x['rho'],x['active_B'])
if __name__=='__main__':main()
