"""Audit signed radial channels, loss split and positive/negative envelope domination."""
import sys,json,numpy as np
for path in sys.argv[1:]:
 d=json.load(open(path));errs=[]
 for r in d['rows']:
  assert r['loss_split_relative']<1e-12 and r['loss_direct_relative']<1e-12 and r['radial_source_relative']<1e-12
  loss=np.array(r['loss_at_receiver']);assert np.all(loss>=0)
  assert abs(loss[0]-sum(loss[1:]))<1e-12*max(1.,loss[0])
  for a in [r['killed'],r['unkilled']]:
   vals=np.array(a['per_record']);p=vals.sum(0)
   assert np.all(vals[:,3:]>=-1e-13)
   assert abs(sum(p[:3])-a['signed'])<1e-12
   assert abs(sum(p[:3])-p[3]+p[4])<1e-10
  assert r['envelope_violation']<1e-12
  assert r['killed']['positive']<=r['unkilled']['positive']+1e-12
  assert r['killed']['negative']<=r['unkilled']['negative']+1e-12
  errs.append(max(r['loss_split_relative'],r['loss_direct_relative'],r['radial_source_relative']))
 print(path,'records',sum(x['jump'] for x in d['rows']),'loss/radial max relative',max(errs),'chain max',max(x['maxchain'] for x in d['rows']),'envelope violation',max(x['envelope_violation'] for x in d['rows']),'gate violation max',max(x.get('gate_upper_violation',0) for x in d['rows']))
