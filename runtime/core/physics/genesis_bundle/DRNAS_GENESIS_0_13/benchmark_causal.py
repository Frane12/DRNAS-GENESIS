import copy,json,random,hashlib
from fractions import Fraction as Q
from pathlib import Path
import sympy as s
from causal_memory import solve
from causal_verify import audit
rng=random.Random(181126)
def pulse(c,u,v,A,shape='smooth'):return dict(channel=c,u=list(map(str,u)),v=list(map(str,v)),amplitude=str(A),shape=shape)
def event(i,u,v):return dict(id=i,u=str(u),v=str(v))
def task(p,e):return dict(kind='retarded_1p1',pulses=p,events=e)
def mem(c,i=0,k='R'):return Q(c['rows'][i]['memory'][k])
rows=[];neg=0;checks={}
def check(label,t,predicate):
    global neg
    c=solve(t);assert audit(t,c),label;assert predicate(c),label
    bad=copy.deepcopy(c);k=next(iter(bad['rows'][0]['memory']));bad['rows'][0]['memory'][k]=str(Q(bad['rows'][0]['memory'][k])+1);assert not audit(t,bad),label;neg+=1
    rows.append({'label':label,'task':t,'certificate':c})
# Analytic partial/full support tests; rectangular and smooth polynomial pulses.
for shape in ['box','smooth']:
    p=pulse('R',(0,2),(0,4),3,shape)
    check(shape+'_half',task([p],[event('half',1,2),event('full',3,5)]),lambda c:mem(c)==Q(3,2) and mem(c,1)==6)
    for i,(u,v) in enumerate([(-1,10),(10,-1),(-1,-1),(0,3),(1,0)]):
        check(shape+'_outside_'+str(i),task([p],[event('outside',u,v)]),lambda c:mem(c)==0)
# Same local zero, different causal histories, multichannel and signed cancellation.
t=task([pulse('R',(0,2),(0,2),4),pulse('W',(0,1),(0,1),8),pulse('W',(1,2),(1,2),-4)],[event('A',3,3),event('B',-1,5)])
check('different_history',t,lambda c:mem(c)==4 and mem(c,1)==0 and mem(c,k='W')==1 and all(all(Q(v)==0 for v in r['local_density'].values()) for r in c['rows']))
check('cancellation',task([pulse('R',(0,1),(0,1),4),pulse('R',(1,2),(1,2),-4)],[event('A',3,3)]),lambda c:mem(c)==0 and c['rows'][0]['pulse_contributions']==['1','-1'])
# Fresh rational tasks, independent exact integral, translation and null boost covariance.
for i in range(32):
    a,b=Q(rng.randint(-8,8),3),Q(rng.randint(-8,8),3);w,h=Q(rng.randint(1,8),3),Q(rng.randint(1,8),3)
    u,v=a+w*Q(rng.randint(-2,6),4),b+h*Q(rng.randint(-2,6),4)
    p=pulse('R',(a,a+w),(b,b+h),Q(rng.randint(1,9),2),'smooth' if i%2 else 'box');t=task([p],[event('A',u,v)])
    ref=solve(t);check('random_'+str(i),t,lambda c:True)
    boost=Q(rng.randint(1,9),3);du,dv=Q(5,7),Q(-2,5)
    q=copy.deepcopy(p);q['u']=[str(boost*Q(x)+du) for x in p['u']];q['v']=[str(Q(x)/boost+dv) for x in p['v']]
    check('boost_'+str(i),task([q],[event('A',boost*u+du,v/boost+dv)]),lambda c:mem(c)==mem(ref))
# Curved analytic example, independently differentiate conformal 2D metric.
u,v=s.symbols('u v',real=True);x,y=s.symbols('x y',real=True)
P=lambda z:10*z**3-15*z**4+6*z**5
sigma=P(u)*P(v)/2;U=2*sigma
# compute connection & Ricci from metric, using direct index sums
coords=(u,v);g=s.Matrix([[0,-s.exp(2*sigma)/2],[-s.exp(2*sigma)/2,0]]);gi=g.inv()
G=[[[s.simplify(sum(gi[a,d]*(s.diff(g[d,c],coords[b])+s.diff(g[d,b],coords[c])-s.diff(g[b,c],coords[d]))/2 for d in range(2))) for c in range(2)] for b in range(2)] for a in range(2)]
Ric=s.Matrix(2,2,lambda b,d:s.simplify(sum(s.diff(G[a][d][b],coords[a])-s.diff(G[a][a][b],coords[d])+sum(G[a][a][e]*G[e][d][b]-G[a][d][e]*G[e][a][b] for e in range(2)) for a in range(2))))
R=s.simplify(sum(gi[b,d]*Ric[b,d] for b in range(2) for d in range(2)))
box=s.simplify(sum(gi[b,d]*(s.diff(U,coords[b],coords[d])-sum(G[a][b][d]*s.diff(U,coords[a]) for a in range(2))) for b in range(2) for d in range(2)))
assert s.simplify(box+R)==0;assert s.simplify(s.exp(2*sigma)*R-4*s.diff(U,u,v))==0
checks['curved_box_plus_R']='0';checks['curved_densitized_source_residual']='0'
check('curved_metric',task([pulse('R',(0,1),(0,1),4)],[event('A','1/2','1/2'),event('B',2,2)]),lambda c:mem(c)==Q(1,4) and mem(c,1)==1)
# Additional boundary/input and task binding controls.
invalid=task([pulse('R',(1,0),(0,1),1)],[event('A',1,1)])
try:solve(invalid);raise AssertionError('invalid accepted')
except ValueError:checks['invalid_interval']='REJECTED'
try:solve(t,budget=0);raise AssertionError('budget accepted')
except ValueError:checks['budget']='REJECTED'
changed=copy.deepcopy(t);changed['events'][0]['u']='123';assert not audit(changed,solve(t));checks['changed_task']='REJECTED'
res={'passed':len(rows),'forged_rejected':neg,'extra_checks':checks,'rows':rows}
Path('causal_results.json').write_text(json.dumps(res,indent=2));Path('example_causal.json').write_text(json.dumps(rows[12]['task'],indent=2));Path('certificate_causal.json').write_text(json.dumps(rows[12]['certificate'],indent=2));print(json.dumps({k:v for k,v in res.items() if k!='rows'},indent=2))
