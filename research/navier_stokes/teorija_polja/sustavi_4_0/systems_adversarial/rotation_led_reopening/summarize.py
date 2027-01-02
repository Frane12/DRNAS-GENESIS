import json,glob,numpy as np, pathlib
def read(f):return json.load(open(f))
def summary(d):
 rows=[]
 for k in range(2):
  r=d['times']; t=np.array([x['t'] for x in r]);B=np.array([x['rows'][k]['Beig'] for x in r]);I=np.array([x['rows'][k]['Ieig'] for x in r]);O=np.array([x['rows'][k]['Oeig'] for x in r]);trace=np.array([np.trace(x['rows'][k]['I']) for x in r])
  i=np.where((I[:,1]<-.002)&(O[:,0]>.002))[0]
  hits=[j for j in range(len(t)-2) if np.min(B[j:j+3,0])>.002]
  j=hits[0] if hits else None
  record=dict(forecast=d['initial']['rows'][k]['forecast'],max_min_B=float(B[:,0].max()),first_angle_only=float(t[i[0]]) if len(i) else None,first_event=float(t[j]) if j is not None else None,previous=float(t[j-1]) if j else None,at_event=dict(B=B[j].tolist(),I=I[j].tolist(),O=O[j].tolist(),traceI=float(trace[j])) if j is not None else None,tail_end=float(r[-1]['tailZ']))
  rows.append(record)
 return dict(case=d['case'],N=d['N'],dt=d['dt'],power=d['power'],end=d['times'][-1]['t'],E0=d['times'][0]['E'],E1=d['times'][-1]['E'],Z0=d['times'][0]['Z'],Z1=d['times'][-1]['Z'],tail_max=max(x['tailZ'] for x in d['times']),div=max(x['div'] for x in d['times']),closure=max(y['closure'] for x in d['times'] for y in x['rows']),trace_angle=max(abs(np.trace(y['O'])) for x in d['times'] for y in x['rows']),split_error=max(np.max(abs(np.array(y['B'])-sum(np.array(y[q]) for q in ['Is','Os','Iv','Ov','R']))) for x in d['times'] for y in x['rows']),rows=rows)
all={}
for f in sorted(glob.glob('base_*.json')+glob.glob('P[123]_*.json')+glob.glob('construct_*.json')+glob.glob('pressure_*.json')):
 all[f]=summary(read(f))
json.dump(all,open('summary.json','w'),indent=2)
for f,s in all.items():
 print(f,s['end'],[(r['forecast'],r['first_angle_only'],r['first_event'],round(r['max_min_B'],6)) for r in s['rows']])
