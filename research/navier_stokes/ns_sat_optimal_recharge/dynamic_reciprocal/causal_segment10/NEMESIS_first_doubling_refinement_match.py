#!/usr/bin/env python3
"""Compare independent t0 native Galerkin replays; never promote finite data to R3."""
import argparse,pathlib,json,csv,numpy as np
def compare(a,b):
 x=np.load(a);y=np.load(b);xu=x['u'];yu=y['u'];S={tuple(k):i for i,k in enumerate(x['k'])};T={tuple(k):i for i,k in enumerate(y['k'])};ks=sorted(S.keys()|T.keys())
 d=den=0.;Udiff=Zdiff=0.
 for k in ks:
  l=sum(z*z for z in k);w=2 if k[2]>0 else 1
  v=xu[:,S[k]] if k in S else np.zeros(3);u=yu[:,T[k]] if k in T else np.zeros(3)
  d+=w*l*l*float(np.vdot(v-u,v-u).real);den+=w*l*l*float(np.vdot(u,u).real)
 return float(np.sqrt(d/max(den,1e-300)))
def main():
 p=argparse.ArgumentParser();p.add_argument('root',type=pathlib.Path);a=p.parse_args();d=a.root
 tags=['N320-primary','N320-half','N352-spatial'];res={};missing=[]
 for tag in tags:
  f=d/tag/'summary.json'
  if f.exists():res[tag]=json.load(open(f))
  else:
   s=d/tag/'status.json';missing.append(dict(tag=tag,status=json.load(open(s)) if s.exists() else 'missing status'))
 out=dict(scope='Independent fixed-datum t0 numerical lanes only; no continuous R3 theorem; stages not joined across lanes.',missing=missing,lanes=res)
 if missing:out['gate']=False
 else:
  base=d/tags[0];pairs={}
  for tag in tags[1:]:
   other=d/tag;common=sorted(set(res[tags[0]]['samples'])&set(res[tag]['samples']))
   comparisons={fn:compare(base/fn,other/fn) for fn in common}
   assert len(common)>=14 and 'terminal.npz' in common
   a0=res[tags[0]];a1=res[tag]
   e=max(abs(a0[k]-a1[k])/max(1.,abs(a1[k])) for k in ('endpoint_I','J','Theta','Pj','Aclock','Bclock','Eclock','Dclock','phase_cross'))
   def read_rows(p):
    with open(p/'signed_history.csv') as f:return list(csv.DictReader(f))
   rr0=read_rows(base);rr1=read_rows(other);moment_err=0.
   for fn in common:
    if fn=='terminal.npz': r0=rr0[-1];r1=rr1[-1]
    else:
     t=int(fn.removeprefix('sample_').removesuffix('.npz'))/1e8;r0=min(rr0,key=lambda r:abs(float(r['t'])-t));r1=min(rr1,key=lambda r:abs(float(r['t'])-t));assert abs(float(r0['t'])-t)<1e-10 and abs(float(r1['t'])-t)<1e-10
    for k in ('U','Z','A','P'):moment_err=max(moment_err,abs(float(r0[k])-float(r1[k]))/max(1.,abs(float(r1[k]))))
   ma=max(comparisons.values());pairs[tag]=dict(H2=ma,per_sample=comparisons,signed_summary_relmax=e,passage_time_difference=abs(a0['terminal']-a1['terminal']),H2_pass=ma<1e-6,signed_pass=e<5e-7,moment_err=moment_err,moment_pass=moment_err<5e-7)
  selfgate=all(v['all_accepted_sha_verified'] and v['replay_verified_count']==v['steps']+1 and len(v['relative_time_pairs'])==12 and abs(v['relative_force_temporal_determinant']['variance_residual'])<1e-9*max(1.,v['relative_force_temporal_determinant']['positive']) and all(abs(r['relative_square_residual'])<1e-9*max(1.,abs(r['mean_square'])) and abs(r['exchange_error'])<1e-9*max(1.,abs(r['exchange'])) and r['common_heat_decomposition_squared_error']<1e-12*max(1.,r['force_difference2']) for r in v['relative_time_pairs']) and abs(v['Z']-2*v['M'])/(2*v['M'])<1e-8 and v['max_stage_tail']<=1e-4 and v['max_stage_CFL']<=.2 and abs(v['J_defect'])/v['endpoint_I']<1e-5 and abs(v['gram_telescope_defect'])<1e-9*max(1.,v['new_grad2']) and abs(v['old_telescope_defect'])<1e-9*max(1.,abs(v['phase_cross'])) for v in res.values())
  out.update(pairs=pairs,selfgate=selfgate,gate=selfgate and all(v['H2_pass'] and v['signed_pass'] and v['moment_pass'] for v in pairs.values()))
 # A failed gate is an explicit rejected numerical certificate, not a workflow error.
 pathlib.Path('matched.json').write_text(json.dumps(out,indent=2,sort_keys=True));print('NEMESIS_FIRST_DOUBLING_MATCH',json.dumps(out),flush=True)
if __name__=='__main__':main()
