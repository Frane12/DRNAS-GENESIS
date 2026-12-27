#!/usr/bin/env python3
"""Frozen all-four-degree heldout actual original C12 verdict, each stage preserves previous outputs."""
import json,sys
f=json.load(open(sys.argv[1]));a=json.load(open(sys.argv[2]));assert a['field_sha']==f['field_sha'] and a['N']==64 and a['T']>=.75-1e-12
rows=[r for r in a['rows'] if .6-1e-12<=r['t']<=a['T']+1e-12];assert rows and abs(rows[0]['t']-.6)<1e-12
def value(r,k):
 if k=='net':return r['net_shifted']*r['sprime']
 if k=='product_log_rate':return (r['chi']-1)*r['sprime']
 return r['Z']-a['nu']**2/52
out={}
for k,m in f['models'].items():
 actual=[(r['t'],value(r,k)) for r in rows];events=[dict(bracket=[t,u],before=v,after=w,crossing='down' if w<v else 'up') for (t,v),(u,w) in zip(actual,actual[1:]) if v*w<0]
 result={}
 for degree,q in m.items():
  md=q['lanes']['N64-spatial'];errs={}
  for t,p in md['predictions'].items():
   if float(t)>a['T']+1e-12:continue
   v=next(x for s,x in actual if abs(s-float(t))<1e-12)
   errs[t]=dict(actual=v,predicted=p,signed_error=p-v,relative_error=(p-v)/max(abs(v),1e-300))
  roots=md['roots']['in_window_sorted'];observed_down=[x for x in events if x['crossing']=='down'];candidate_judgement=[]
  for r in roots:
   t=r['t'];candidate_judgement.append(dict(root=r,status=('not_reached' if t>a['T'] else 'actual_transition_bracket_contains_model' if any(x['bracket'][0]<=t<=x['bracket'][1] and x['crossing']==r['crossing'] for x in events) else 'not_confirmed_at_model_time')))
  result[degree]=dict(errors=errs,root_candidates=candidate_judgement,all_polynomial_roots_raw=md['roots']['all_polynomial_roots_raw'],rigorous_root_claim=None)
 out[k]=dict(models=result,actual_range=[min(x for t,x in actual),max(x for t,x in actual)],actual_sampled_transitions=events,right_censored=(a['T'] if not events else None))
report=dict(scope='Actual periodic finite Galerkin C12 original signed shifted F prospective test. Frozen .60 native coefficients not modified even on actual future threshold crossing. No temporal remainder certificate, all model errors/roots kept, no extrapolated proof.',T=a['T'],field_sha=a['field_sha'],actual_activation_branch_changes=[dict(t=r['t'],chi=r['chi'],z=r['z']) for r in rows if r['chi']<=1 or r['z']>=0],results=out)
json.dump(report,open(sys.argv[3],'w'),sort_keys=True);print('C12_FOUR_DEGREE_HOLDOUT_VERDICT',json.dumps(report),flush=True)
