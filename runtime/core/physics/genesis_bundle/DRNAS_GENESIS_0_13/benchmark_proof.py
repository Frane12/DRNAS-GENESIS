"""Frozen synthetic transfer benchmark: three application models, exact labelled controls."""
import argparse, json, random, time, copy, hashlib
from pathlib import Path
from fractions import Fraction as Q
import sympy as sp
from proof_synthesis import run,MODES
from audit_proof_synthesis import verify
ROOT=Path(__file__).parent
x=sp.Symbol('x')
def encode(p):
    p=sp.Poly(p,x,domain='QQ');return ['0'] if p.is_zero else [str(p.nth(i)) for i in range(p.degree()+1)]
def task(id,domain,kind,expected,interval=(0,1),**p):
    return dict(id=id,domain=domain,kind=kind,expected=expected,interval=list(map(str,interval)),**{k:encode(v) for k,v in p.items()})
def generate(seed,count=18):
    rng=random.Random(seed);rows=[]
    for domain in ('gravity-toy','quantum-density','em-energy'):
        for i in range(count):
            r=Q(rng.choice([2,3,4,5,6,7]),9);c=Q(rng.randrange(2,8),10);e=Q(1,rng.choice([300,900,2700,8100]));t=i%6
            # Ground truth from construction; only expanded coefficients enter solver.
            if t==0:f=(x-r)**2
            elif t==1:f=(x-c)**2+e
            elif t==2:f=(x-r)**2*((x-c)**2+e)
            elif t==3:f=x*(1-x)*(x-r)**2*((x-c)**2+e)
            elif t==4:f=(x-Q(1,2))**2-e
            else:f=x*(1-x)*((x-c)**2+e)
            expected='REFUTED' if t==4 else 'PROVED';id=f'{domain}-{i:02d}'
            if domain=='gravity-toy':
                # Dimensionless stiffness of a toy radial mode; not Einstein metric inference.
                rows.append(task(id,domain,'scalar',expected,p=f))
            elif domain=='quantum-density':
                # Hermitian trace-one rho, diagonals 1/2, coherence 1/2-f/4.
                # For positive cases 0<=f<=4 follows from x,r,c in [0,1], e<1/100.
                rows.append(task(id,domain,'matrix2',expected,a=Q(1,2),d=Q(1,2),b=Q(1,2)-f/4,c=0))
            else:
                # Normalized two-component quadratic electromagnetic energy, Schur complement f.
                a=1+x/2;b=Q(rng.randrange(-3,4),4)+x/3
                rows.append(task(id,domain,'matrix2',expected,a=a,d=a*b*b+f,b=a*b,c=0))
    # Actual physics reference: timelike Schwarzschild circular orbits (M=1),
    # V''=2(r-6)/(r^3(r-3)); denominator positive on tested ranges.
    r,L=sp.symbols('r L',positive=True);V=(1-2/r)*(1+L**2/r**2)
    curvature=sp.factor(sp.diff(V,r,2).subs(L**2,r**2/(r-3)))
    assert sp.simplify(curvature-2*(r-6)/(r**3*(r-3)))==0
    rows += [task('schwarzschild-stable','gravity-reference','scalar','PROVED',interval=(6,30),p=2*(x-6)),task('schwarzschild-unstable','gravity-reference','scalar','REFUTED',interval=(4,5),p=2*(x-6))]
    # Exact reference: Bloch state rho=1/2[[1+z,x-iy],[x+iy,1-z]],
    # x=t, y=0, z=1-t: |Bloch|<=1 on [0,1]; violation on [1,2].
    rows += [task('bloch-segment','quantum-reference','matrix2','PROVED',a=1-x/2,d=x/2,b=x/2,c=0),task('bloch-outside','quantum-reference','matrix2','REFUTED',interval=(1,2),a=1-x/2,d=x/2,b=x/2,c=0)]
    # Reference normalized EM energy with |magnetoelectric coupling|<=1.
    rows += [task('em-coupling','em-reference','matrix2','PROVED',interval=(-1,1),a=1,d=1,b=x,c=0),task('em-overcoupled','em-reference','matrix2','REFUTED',interval=(1,2),a=1,d=1,b=x,c=0)]
    return rows

def summarize(rows):
    out={}
    for domain in ['ALL']+sorted({r['domain'] for r in rows}):
        group=[r for r in rows if domain=='ALL' or r['domain']==domain];out[domain]={}
        for m in MODES:
            v=[r['modes'][m] for r in group];out[domain][m]=dict(total=len(v),proved=sum(c['status']=='PROVED' and c['accepted'] for c in v),refuted=sum(c['status']=='REFUTED' and c['accepted'] for c in v),unknown=sum(c['status']=='UNKNOWN' for c in v),incorrect=sum(c['status']!='UNKNOWN' and (not c['accepted'] or c['status']!=r['expected']) for r,c in zip(group,v)),work=sum(c['work'] for c in v),seconds=round(sum(c['seconds'] for c in v),6))
    return out

def audit_tamper(task,cert):
    checks=[]
    if cert['status']!='PROVED':return checks
    def mutate(k,fn):
        v=copy.deepcopy(cert);fn(v);checks.append(dict(name=k,rejected=not verify(task,v)))
    mutate('wrong hash',lambda v:v.update(task_sha256='0'*64))
    mutate('wrong coefficient',lambda v:v['rows'][0]['leaves'][0]['coeffs'].__setitem__(0,'999'))
    mutate('negative coefficient',lambda v:v['rows'][0]['leaves'][0]['coeffs'].__setitem__(0,'-1'))
    mutate('wrong square',lambda v:v['rows'][0]['leaves'][0].update(square=['2']))
    mutate('gap',lambda v:v['rows'][0]['leaves'][0].update(lo='1/1000'))
    mutate('wrong minor',lambda v:v['rows'][0].update(minor=99))
    return checks

def main():
    p=argparse.ArgumentParser();p.add_argument('command',choices=['generate','run']);p.add_argument('--seed',type=int,default=202611271441);p.add_argument('--count',type=int,default=18);p.add_argument('--budget',type=int,default=120);p.add_argument('--tasks',default='proof_panel_0_12.json');p.add_argument('--out',default='results_0_12.json');a=p.parse_args();path=Path(a.tasks)
    if a.command=='generate':path.write_text(json.dumps(generate(a.seed,a.count),indent=2));return
    tasks=json.loads(path.read_text());rows=[];tamper=[]
    for i,t in enumerate(tasks):
        # Remove labels and metadata from solver input. IDs, domains, expected values are never seen.
        inp={k:v for k,v in t.items() if k not in ('id','domain','expected')};rows.append(dict(id=t['id'],domain=t['domain'],expected=t['expected'],input=inp,modes={}))
        for m in MODES[i%3:]+MODES[:i%3]:
            start=time.perf_counter();c=run(inp,m,a.budget,10);elapsed=time.perf_counter()-start;c.update(accepted=verify(inp,c),seconds=elapsed);rows[-1]['modes'][m]=c
        print(t['id'],*[f'{m}:{rows[-1]["modes"][m]["status"]}/{rows[-1]["modes"][m]["work"]}' for m in MODES],flush=True)
        if not tamper and rows[-1]['modes']['composed']['status']=='PROVED':tamper=audit_tamper(inp,rows[-1]['modes']['composed'])
    # independent refutation manipulation
    neg=next(r for r in rows if r['modes']['composed']['status']=='REFUTED');c=copy.deepcopy(neg['modes']['composed']);w=next(v for v in c['rows'] if v['status']=='REFUTED');w['witness']='999';tamper.append(dict(name='out-of-domain witness',rejected=not verify(neg['input'],c)))
    c=copy.deepcopy(neg['modes']['composed']);w=next(v for v in c['rows'] if v['status']=='REFUTED');w['value']='-999';tamper.append(dict(name='wrong witness value',rejected=not verify(neg['input'],c)))
    out=dict(seed=a.seed,budget=a.budget,task_file_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),summary=summarize(rows),tamper=tamper,rows=rows);Path(a.out).write_text(json.dumps(out,indent=2));print(json.dumps(out['summary'],indent=2));print('tamper',tamper)
if __name__=='__main__':main()
