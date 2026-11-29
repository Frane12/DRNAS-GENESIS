import json,copy,math
from pathlib import Path
import numpy as np
import mpmath as mp
from relational_engine import solve,audit
P=Path(__file__).parent;rows=[]
for kind in ('flat_polar','sphere','rindler'):
    for i in range(1,7):
        if kind=='sphere':
            t=dict(kind='transport',coords=['x','y'],metric=[[1,0],[0,'cos(x)**2']],A=[0,0],B=[str(i)+'/10','3/4'],vector=[1,0],tensor=[[1,2],[2,4]]);angle=abs(math.sin(i/10)*.75)
        else:
            t=dict(kind='transport',coords=['x','y'],metric=[[1,0],[0,'x**2' if kind=='flat_polar' else '-x**2']],A=[1,0],B=[str(10+i)+'/10','3/4'],negative_directions=int(kind=='rindler'),vector=[1,0],tensor=[[1,2],[2,4]]);angle=0
        c=solve(t);valid=audit(t,c);bad=copy.deepcopy(c);bad['rows'][0]['matrix'][0][0]+=.01;reject=not audit(t,bad)
        M,N=[np.array(r['matrix']) for r in c['rows'][1:3]];H=np.linalg.solve(M,N);obs=math.atan2(abs(H[1,0]),H[0,0]);err=abs(obs-angle)
        assert valid and reject and err<1e-8 and c['path_dependence_detected']==(kind=='sphere'),(kind,i,err)
        rows.append(dict(name=f'{kind}-{i}',task=t,certificate=c,audit=valid,tamper_rejected=reject,expected_angle=angle,observed_angle=obs,angle_error=err));print(kind,i,obs,err,flush=True)
t=rows[6]['task'];q=copy.deepcopy(t);q['metric'][1][1]='4*cos(x)**2';q['B'][1]='3/8';q['tensor']=[[1,1],[1,1]];a=solve(t);b=solve(q);J=np.diag([1.,2.]);err=max(np.max(np.abs(np.array(r['matrix'])-J@np.array(z['matrix'])@np.linalg.inv(J))) for r,z in zip(a['rows'],b['rows']));assert err<1e-8
for d in ['1/100','1/10','1/4','1/2','1','2','5']:
    t=dict(kind='correlation',d=d,L='1',terms=512);c=solve(t);x=mp.mpf(d.split('/')[0])/(mp.mpf(d.split('/')[1]) if '/' in d else 1);ref=float(mp.pi*x*mp.coth(mp.pi*x));bad=copy.deepcopy(c);bad['upper_exact']='0';assert c['lower']<=ref<=c['upper'] and audit(t,c) and not audit(t,bad);rows.append(dict(name='vacuum-'+d,task=t,certificate=c,audit=True,tamper_rejected=True,reference=ref));print('vacuum',d,ref,c['lower'],c['upper'],flush=True)
bad=copy.deepcopy(rows[0]['task']);bad['A']=[0,0]
try:solve(bad);raise AssertionError('degenerate chart accepted')
except ValueError:pass
out=dict(rows=rows,summary=dict(total=len(rows),transport=18,correlation=7,verified=sum(r['audit'] for r in rows),tamper_rejected=sum(r['tamper_rejected'] for r in rows),max_angle_error=max(r.get('angle_error',0) for r in rows),coordinate_error=float(err),max_metric_residual=max(q['metric_residual'] for r in rows[:18] for q in r['certificate']['rows']),path_dependence=6,invalid_geometry_rejected=True))
(P/'relational_results.json').write_text(json.dumps(out,indent=2));(P/'example_relational.json').write_text(json.dumps(rows[6]['task'],indent=2));(P/'certificate_relational.json').write_text(json.dumps(rows[6]['certificate'],indent=2));print(out['summary'],flush=True)
