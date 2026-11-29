import json,copy,math
from pathlib import Path
import numpy as np
from relational_engine import solve,audit
rows=[]
# Radial t,r section of Schwarzschild with r_s=1; external static chart only.
# In static orthonormal frame, boost connection is f'(r)dt/2.
for b in [3,4,5]:
    for dt in [1,2]:
        t=dict(kind='transport',coords=['r','t'],metric=[['1/(1-1/r)',0],[0,'-(1-1/r)']],A=[2,0],B=[b,dt],negative_directions=1,vector=[0,'sqrt(2)'],tensor=[[0,0],[0,2]])
        c=solve(t);assert audit(t,c);bad=copy.deepcopy(c);bad['rows'][1]['vector'][0]+=.1;assert not audit(t,bad)
        a,z=[np.array(r['vector']) for r in c['rows'][1:3]];f=1-1/b;g=np.diag([1/f,-f]);gamma=-a@g@z;rap=math.acosh(max(1,gamma));expected=dt/2*(1/4-1/b**2)
        assert abs(rap-expected)<1e-10 and c['path_dependence_detected'];rows.append(dict(task=t,certificate=c,relative_rapidity=rap,expected=expected,error=abs(rap-expected),tamper_rejected=True,verified=True))
        print(b,dt,rap,expected)
Path('gravity_transport_results.json').write_text(json.dumps(rows,indent=2))
print('max error',max(x['error'] for x in rows))
