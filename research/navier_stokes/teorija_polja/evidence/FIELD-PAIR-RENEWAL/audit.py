import numpy as np, json, glob
from pathlib import Path

def events(q,eta=1.2):
 # A renewal is registered on first sampled rise >=eta from a running trough,
 # only after the preceding peak fell by a factor >=eta. No peak look-ahead.
 hi=lo=0; falling=False; out=[]
 for i in range(1,len(q)):
  if not falling:
   if q[i]>q[hi]: hi=i
   elif q[i]<=q[hi]/eta: lo=i; falling=True
  else:
   if q[i]<q[lo]: lo=i
   elif q[i]>=q[lo]*eta:
    out.append((hi,lo,i)); hi=i; falling=False
 return out

def audit(p,eta=1.2):
 a=np.load(p); q=a['q']; e=a['e']; l=a['l']; t=a['t']; B=a['B']; N=q.shape[1]; E=a['E']
 Lq=np.log(q/q[0]); Le=np.log(e/e[0]); Lg=-2*np.log(l/l[0]); db=B[:,:,10:13]; err=Lq-db.sum(2)
 qerr=q-q[0]-B[:,:,2:5].sum(2); erel=float(np.linalg.norm(qerr)/np.linalg.norm(abs(B[:,:,2:5]).sum(2)))
 lerr=Lg-db[:,:,2]; Cplus=(B[-1,:,13]+B[-1,:,12])/2; Cminus=(B[-1,:,13]-B[-1,:,12])/2
 pos=np.maximum(np.diff(Lq,axis=0),0).sum(0); neg=-np.minimum(np.diff(Lq,axis=0),0).sum(0)
 rows=[]; counts=np.zeros(N,int); geom_counts=counts.copy(); peak_growth_counts=counts.copy()
 for j in range(N):
  for hi,lo,up in events(q[:,j],eta):
   counts[j]+=1; eg=float(np.log(e[up,j]/e[lo,j])); gg=float(-2*np.log(l[up,j]/l[lo,j])); qg=float(np.log(q[up,j]/q[lo,j])); geom_counts[j]+=eg<0
   peak_growth_counts[j]+=q[up,j]>q[hi,j]
   rows.append(dict(j=j,prior_peak_t=float(t[hi]),trough_t=float(t[lo]),trigger_t=float(t[up]),prior_q=float(q[hi,j]),q0=float(q[lo,j]),q1=float(q[up,j]),e0=float(e[lo,j]),e1=float(e[up,j]),l0=float(l[lo,j]),l1=float(l[up,j]),log_e=eg,log_geom=gg,log_q=qg,log_terms=(B[up,j,10:13]-B[lo,j,10:13]).tolist(),q_terms=(B[up,j,2:5]-B[lo,j,2:5]).tolist()))
 result=dict(file=Path(p).name,eta=eta,nsamples=len(t),pairs=N,t_final=float(t[-1]),E0=float(E[0]),E1=float(E[-1]),max_abs_global_energy_defect=float(np.max(abs(E-E[0]+a['global_diss']))),max_div=float(a['div'].max()),max_det_err=float(abs(a['det']-1).max()),max_tail=float(a['tail'].max()),min_l=float(l.min()),min_e=float(e.min()),mean_q0=float(q[0].mean()),mean_q1=float(q[-1].mean()),max_q0=float(q[0].max()),max_q1=float(q[-1].max()),max_q=float(q.max()),max_q_at=[float(t[np.unravel_index(q.argmax(),q.shape)[0]]),int(np.unravel_index(q.argmax(),q.shape)[1])],q_budget_rel_error=erel,log_q_endpoint_identity_max=float(abs(Lq-Le-Lg).max()),log_budget_rel_error=float(np.linalg.norm(err)/np.linalg.norm(abs(db).sum(2))),log_budget_median_final_abs=float(np.median(abs(err[-1]))),log_budget_max_final_abs=float(abs(err[-1]).max()),geometry_log_max_abs_defect=float(abs(lerr).max()),geometry_log_rms_defect=float(np.sqrt(np.mean(lerr*lerr))),median_positive_compression=float(np.median(Cplus)),median_positive_expansion=float(np.median(Cminus)),median_cancellation=float(np.median(1-abs(Cplus-Cminus)/(Cplus+Cminus))),num_renewals=int(counts.sum()),pairs_renewals=int((counts>0).sum()),pairs_multi=int((counts>=2).sum()),max_cycles=int(counts.max()),geo_renewals=int(geom_counts.sum()),geo_pairs=int((geom_counts>0).sum()),geo_multi=int((geom_counts>=2).sum()),trigger_exceeds_previous_peak=int(peak_growth_counts.sum()),count_bound_max_excess=float((counts*np.log(eta)-pos).max()),renewals=rows,counts=counts.tolist(),geo_counts=geom_counts.tolist())
 # Peak-to-peak comparison, not trough-to-first-threshold comparison.
 peaks=[]; repeated=0; repeated_geom=0; geom_slack=[]; sample_geom_slack=[]
 for j in range(N):
  ev=events(q[:,j],eta); prs=[]; costs=[]
  for k,(hi,lo,up) in enumerate(ev):
   nxt=ev[k+1][0] if k+1<len(ev) else up+int(np.argmax(q[up:,j]))
   rat=float(q[nxt,j]/q[hi,j]); er=float(e[nxt,j]/e[hi,j]); lr=float(l[nxt,j]/l[hi,j]); pr=dict(j=j,prior_t=float(t[hi]),next_t=float(t[nxt]),prior_q=float(q[hi,j]),next_q=float(q[nxt,j]),q_ratio=rat,e_ratio=er,l_ratio=lr,prior_e=float(e[hi,j]),next_e=float(e[nxt,j]),prior_l=float(l[hi,j]),next_l=float(l[nxt,j]),log_terms=(B[nxt,j,10:13]-B[hi,j,10:13]).tolist(),q_terms=(B[nxt,j,2:5]-B[hi,j,2:5]).tolist(),q_defect=float(q[nxt,j]-q[hi,j]-sum(B[nxt,j,2:5]-B[hi,j,2:5])),last_at_endpoint=bool(nxt==len(t)-1)); prs.append(pr); peaks.append(pr)
   if e[up,j]<e[lo,j]: costs.append(float(-2*np.log(l[up,j]/l[lo,j])))
  if len(prs)>=2 and all(r['q_ratio']>=eta for r in prs):
   repeated+=1; repeated_geom+=all(r['e_ratio']<1 for r in prs)
  if costs:
   geom_slack.append(float(Cplus[j]-sum(costs)));sample_geom_slack.append(float(np.maximum(np.diff(Lg[:,j]),0).sum()-sum(costs)))
 result.update(peak_growth_count=sum(r['q_ratio']>=eta for r in peaks),peak_growth_e_down_count=sum(r['q_ratio']>=eta and r['e_ratio']<1 for r in peaks),pairs_all_peak_growth_repeated=repeated,pairs_all_peak_growth_repeated_e_down=repeated_geom,min_geometry_budget_slack=min(geom_slack,default=None),min_sample_geometry_budget_slack=min(sample_geom_slack,default=None),threshold_sensitivity=[dict(eta=x,renewals=sum(len(events(q[:,j],x)) for j in range(N)),multi=sum(len(events(q[:,j],x))>=2 for j in range(N))) for x in (1.1,1.2,1.3,1.5)],peaks=peaks)
 return result
if __name__=='__main__':
 for p in sorted(glob.glob(str(Path(__file__).parent/'renewal_*.npz'))):
  r=audit(p); Path(p.replace('.npz','.json')).write_text(json.dumps(r,indent=2)); print(json.dumps({k:v for k,v in r.items() if k not in ('renewals','counts','geo_counts','peaks')},indent=2));
  j=int(np.argmax(r['geo_counts'])); print('best geom pair:',j, 'events:',[v for v in r['renewals'] if v['j']==j]);
