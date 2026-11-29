import json,copy,random
from pathlib import Path
import sympy as s
from observer_engine import solve,audit,synthesize
P=Path(__file__).parent
I=[[int(i==j) for j in range(4)] for i in range(4)];eta=[[-1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1]]
frame=[[1,1,0,0],['1/2','-1/2',0,0],[0,0,1,0],[0,0,0,1]]
def wave(a,b,u=1):return dict(kind='metric',coords=['u','v','x','y'],metric=[[f'({a}*(x**2-y**2)+2*({b})*x*y)/u**2',-1,0,0],[-1,0,0,0],[0,0,1,0],[0,0,0,1]],point=[u,0,0,0],frame=frame)
def flrw(p):return dict(kind='metric',coords=['t','x','y','z'],metric=[[-1,0,0,0],[0,f't**({p[0]})',0,0],[0,0,f't**({p[1]})',0],[0,0,0,f't**({p[2]})']],point=[1,0,0,0],frame=I)
def em(a,b):return dict(kind='two_form',coords=['t','x','y','z'],metric=eta,tensor=[[0,a,0,0],[-a,0,0,-b],[0,0,0,0],[0,b,0,0]],point=[0]*4,frame=I)
train=[wave(0,0),wave(1,0),flrw(['4/3']*3),flrw(['-2/3','4/3','4/3'])];cal=[solve(t) for t in train];policy=synthesize(cal);assert policy['selected']
(P/'observer_policy.json').write_text(json.dumps(policy,indent=2));rng=random.Random(73191);panel=[]
for i in range(8):
    a,b=rng.randint(-4,4),rng.randint(-4,4)
    if a==b==0:a=1
    panel.append((f'wave-{i}',wave(a,b,rng.randint(1,3)),True))
for i,p in enumerate([['0']*3,['2','0','0'],['2']*3,['4/3']*3,['-2/3','4/3','4/3'],['-2','1','3']]):panel.append((f'geometry-{i}',flrw(p),i not in (0,1)))
for i in range(8):
    a=rng.randint(1,9);panel.append((f'em-null-{i}',em(a,a),True))
for i in range(4):panel.append((f'em-electric-{i}',em(rng.randint(1,9),0),True))
for i in range(2):panel.append((f'em-zero-{i}',em(0,0),False))
(P/'observer_panel.json').write_text(json.dumps(panel,indent=2));rows=[]
for name,t,expected in panel:
    c=solve(t,policy);verified=audit(t,c);bad=copy.deepcopy(c);bad['observer_norm']='999999999';tamper=not audit(t,bad)
    assert verified and tamper and c['nonzero']==expected and (s.Rational(c['observer_norm'])>0)==expected,(name,c,verified,tamper)
    rows.append(dict(name=name,kind=t['kind'],task=t,certificate=c,verified=verified,tamper_rejected=tamper,baseline_correct=(c['lorentz_norm']!='0')==expected));print(name,c['lorentz_norm'],c['observer_norm'],flush=True)
t=wave(2,3);t2=copy.deepcopy(t);t2['metric'][0][0]='(2*((2*x)**2-y**2)+6*(2*x)*y)/u**2';t2['metric'][2][2]=4;t2['frame'][2][2]='1/2'
a=solve(t);b=solve(t2);assert audit(t2,b) and a['observer_norm']==b['observer_norm'] and a['lorentz_norm']==b['lorentz_norm']
boost=[['5/3','4/3',0,0],['4/3','5/3',0,0],[0,0,1,0],[0,0,0,1]];t3=copy.deepcopy(t);F=s.Matrix(frame).applyfunc(s.Rational)*s.Matrix(boost).applyfunc(s.Rational);t3['frame']=[[str(v) for v in F.row(i)] for i in range(4)]
c=solve(t3);assert audit(t3,c) and c['lorentz_norm']==a['lorentz_norm'] and c['observer_norm']!=a['observer_norm']
bad=copy.deepcopy(t);bad['frame'][0][0]=2
try:solve(bad);raise AssertionError('bad frame accepted')
except ValueError:pass
out={'policy':policy,'training':cal,'rows':rows,'summary':{'total':len(rows),'verified':sum(r['verified'] for r in rows),'tamper_rejected':sum(r['tamper_rejected'] for r in rows),'baseline_correct':sum(r['baseline_correct'] for r in rows),'collisions':sum(r['certificate']['collision'] for r in rows),'observer_correct':len(rows)},'coordinate_check':{'base':a,'rescaled_chart':b},'boost_check':{'base':a,'boosted':c},'invalid_frame_rejected':True}
(P/'observer_results.json').write_text(json.dumps(out,indent=2));print(out['summary'],flush=True)
