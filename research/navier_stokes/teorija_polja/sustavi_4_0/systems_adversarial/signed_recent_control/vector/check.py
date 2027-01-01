import json,sys,math,numpy as np
for p in sys.argv[1:]:
 d=json.load(open(p));rows=d['rows'];err=0
 for r in rows:
  a=np.array(r['actual_vector']);v=np.array(r['response_vectors']);n=np.array(r['direction']);assert abs(np.linalg.norm(a)-r['actual'])<1e-14
  x=v@n;assert np.max(abs(x-np.array([r['physical'],r['e'],r['observation']])))<1e-14
  assert abs(np.linalg.norm(a)-x.sum()-r['same_receiver_error'])<1e-14
  assert np.linalg.norm(a-v.sum(axis=0))<=r['closure_sup']+1e-14
  err=max(err,r['closure_sup'])
 r=rows[-1];print(p,'nrows',len(rows),'max closure',err,'last',r['actual'],r['physical'],r['e'],r['observation'],'separate maxima',sum(r['separate_norm_max']),'coherence',r.get('physical_coherence'),'M',r.get('physical_absolute_receiver'))
 assert r['physical']>0 and r['e']<0
