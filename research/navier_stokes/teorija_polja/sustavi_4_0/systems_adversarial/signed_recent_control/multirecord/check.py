"""Audit signed record sums, variance split and observer domination."""
import sys,json,numpy as np
for path in sys.argv[1:]:
 d=json.load(open(path)); mx=0.;tri=0.;chain=0.
 for r in d['rows']:
  if 'receiver' not in r:continue
  chain=max(chain,r['maxchain'])
  tri=max(tri,r['max_triangle_violation'])
  for a in [r['receiver'],r['max_response_receiver']]:
   B=np.array(a['per_record_vector']);M=np.array(a['per_record_absolute']);mass=M.sum();W=B.sum(0);assert np.all(M>=-1e-14)
   assert abs(np.linalg.norm(W)-a['physical'])<=1e-13
   assert abs(mass-a['absolute'])<=1e-13
   assert np.all(np.linalg.norm(B,axis=1)<=M+1e-13)
   if mass>0:
    z=W/mass;e=np.divide(B,M[:,None],out=np.zeros_like(B),where=M[:,None]>0);w=M/mass;w1=np.sum(w*(1-np.sum(e*e,axis=1)));w2=np.sum(w*np.sum((e-z)**2,axis=1))
    err=abs(1-z@z-w1-w2);mx=max(mx,err)
    assert abs(w1-a['within'])<1e-12 and abs(w2-a['between'])<1e-12 and err<1e-12
 assert tri<1e-12 and chain<1e-10
 print(path,'records',sum(r['jump'] for r in d['rows']),'chain:',chain,'triangle:',tri,'variance:',mx)
