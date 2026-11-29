import random,json
from pathlib import Path
from fractions import Fraction as Q
from universal_engine import run
from audit_universal import verify
rng=random.Random(2402);rows=[]
# Positive damping d, stiffness k, underdamped: eigenvalues have real part -d/2.
# Euler squared spectral radius 1-d*h+k*h², backward 1/(1+d*h+k*h²).
for j in range(24):
 d=Q(rng.randint(1,5),2);k=d*d+Q(rng.randint(1,9),3);h=d/k*Q(rng.choice([1,2,3,4,5,6,7]),4)
 for name in ('forward','backward'):
  if name=='forward':B=[[1,h],[-k*h,1-d*h]];r=1-d*h+k*h*h
  else:
   z=1+d*h+k*h*h;B=[[(1+d*h)/z,h/z],[-k*h/z,1/z]];r=1/z
  t={'B':[[str(x) for x in row] for row in B]};rows.append({'input':t,'method':name,'d':str(d),'k':str(k),'h':str(h),'expected_stable':r<1,'spectral_radius_squared':str(r)})
Path('fresh_transfer_panel.json').write_text(json.dumps(rows,indent=2))
for row in rows:
 c=run(row['input']);assert verify(row['input'],c);assert (c['status']=='CERTIFIED_STABLE')==row['expected_stable'];row['certificate']=c
Path('fresh_transfer_results.json').write_text(json.dumps(rows,indent=2));print('fresh',len(rows),'stable',sum(r['expected_stable'] for r in rows),'not strict',sum(not r['expected_stable'] for r in rows))
