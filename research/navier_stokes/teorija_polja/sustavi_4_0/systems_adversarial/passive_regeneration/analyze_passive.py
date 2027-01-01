import json,sys,numpy as np
from pathlib import Path

def tr(x):return np.trace(x,axis1=-2,axis2=-1).tolist()
def row_metrics(r,key):
 a=r[key];return {k:a[k] for k in ('Z','Z_passive','Z_fresh','cross','closure','actual_L1','energy_bound','M','passive_ratio','global_price','zone_price','local_closure')}|{k:tr(a[k]) for k in ('local_actual','local_passive','local_fresh','local_cross')}|{'smooth_price':{str(x['kap']):x['price'] for x in a['sectors']},'smooth_closure':max(x['closure'] for x in a['sectors'])}
def analyze(path):
 d=json.load(open(path));r=d['rows'];spec=d['spec'];born=d['born'];z=np.array([a['Z'] for a in r]);out=dict(spec=spec,born=born,last_t=r[-1]['t'],last_ratio=float(z[-1]/spec['Z0']));
 if born:
  out['first_record']=row_metrics(r[born[0]],'old');out['first_record']['t']=r[born[0]]['t'];
  out['last_recent']=row_metrics(r[-1],'recent');out['sum_separate_record_prices']={k:out['first_record'][k]+out['last_recent'][k] for k in ('global_price','zone_price','actual_L1','energy_bound')};out['sum_smooth_price']={k:out['first_record']['smooth_price'][k]+out['last_recent']['smooth_price'][k] for k in out['first_record']['smooth_price']}
 out['last_old']=row_metrics(r[-1],'old');out['checks']={k:max(a[key][k] for a in r for key in ('old','recent') if a[key]) for k in ('closure','local_closure')};out['checks']['smooth_closure']=max(v['closure'] for a in r for key in ('old','recent') if a[key] for v in a[key]['sectors']);
 f=Path(path).parent.parent/f'ref{spec["N"]}.json'
 if f.exists():
  ref=json.load(open(f))['rows'];out['reference']={'matched_nodes':len(r),'max_E_difference':max(abs(a['E']-b['E']) for a,b in zip(r,ref)),'max_Z_difference':max(abs(a['Z']-b['Z']) for a,b in zip(r,ref)),'different_steps':sum(a['steps']!=b['steps'] for a,b in zip(r,ref)),'max_ledger_difference':max(float(np.max(abs(np.array(a['ledger'])-np.array(b['ledger'])))) for a,b in zip(r,ref))}
 return out
if __name__=='__main__':print(json.dumps({Path(p).parent.name:analyze(p) for p in sys.argv[1:]},indent=2))
