"""Target-free K05 evaluator. python istrazivac.py --hours 6. Checkpoint after each candidate."""
import argparse, hashlib, itertools, json, math, os, time
from pathlib import Path
from functools import lru_cache
p=Path(__file__).resolve().parent
cfg=json.loads((p/'k04_model.json').read_text())
W,Z,mt=80.3692,91.1880,172.76
me,mm,mtau=.00051099895,.1056583755,1.7769
hbar,tau=6.582119569509067e-25,2.1969811e-6
# Each tuple contains a physical sector, options and the tags for the provenance audit.
sectors={'leptons':['none','high_energy','integral'],'heavy_top':['none','leading'],'hadrons':['none','pade4','pade9','pade12','lattice_table']}
benchmark=[302.36,28.93,34.67,6.97,1.22,-1.44,-.13] # Hollik: plus convention, separately evaluated
def gf(a):
    r=(me/mm)**2
    phase=1-8*r-12*r*r*math.log(r)+8*r**3-r**4
    rate_factor=phase + a/(2*math.pi)*(25/4-math.pi**2)
    return math.sqrt(192*math.pi**3*hbar/(tau*mm**5*rate_factor))
def tree(f):
    row=[W,Z,f]
    return sum(c*math.prod(v**e for v,e in zip(row,ex)) for c,ex in zip(cfg['coefficients'],cfg['exponents']))
def closed(m):
    r=(m/Z)**2;b=math.sqrt(1-4*r)
    logratio=2*math.log1p(b)-math.log(4*r)
    return (-8/3+b*b+.5*b*(3-b*b)*logratio)/(3*math.pi)
@lru_cache(None)
def kernel(n):
    total=0
    for m in [me,mm,mtau]:
        r=(m/Z)**2;b=math.sqrt(1-4*r);x0=2*r/(1+b)
        for lo,hi in [(0,x0),(x0,.5)]:
            for j in range(n):
                u=(j+.5)*math.pi/n; s=math.sin(u/2);x=lo+(hi-lo)*s*s
                # factorized argument avoids cancellation near the timelike pair threshold.
                logarg=math.log(abs((x-x0)*(1-x0-x)/r))
                total+=x*(1-x)*logarg*(hi-lo)*math.sin(u)*.5*math.pi/n
    return 4*total/math.pi
@lru_cache(None)
def hadron_kernel(t):
    # Published subtracted lattice HVP in its fitted spacelike domain.
    if not 4<=t<=12:raise ValueError('matching point outside chosen lattice window')
    pi_had=(.1030*t+.0413*t*t)/(1+2.102*t+.352*t*t-.00294*t**3)
    # Free-quark continuation for the DIFFERENCE above that point, spacelike.
    # u,d,s massless; charm,bottom use illustrative fixed masses in GeV.
    shift=2*math.log(Z*Z/t)/(3*math.pi)
    def heavy(n):
        pieces=[]
        for j in range(n):
            theta=(j+.5)*math.pi/n
            sn=math.sin(theta);w=sn*sn/4
            pieces.append(sum(charge*w*sn*math.log1p((Z*Z-t)*w/(m*m+t*w)) for charge,m in [(4/3,1.27),(1/3,4.18)]))
        return math.fsum(pieces)/n
    coarse=heavy(512);fine=heavy(1024)
    assert abs(coarse-fine)<1e-8
    return 4*math.pi*pi_had+shift+fine

def evaluate(methods):
    lepton,top,hadron=methods
    exact=sum(map(closed,[me,mm,mtau]))
    n=0
    if lepton=='high_energy':
        K=sum((2*math.log(Z/m)-5/3)/(3*math.pi) for m in (me,mm,mtau))
    elif lepton=='integral':
        n=32
        while abs(kernel(n)-exact)>1e-6:
            n*=2
            if n>131072:raise ArithmeticError('quadrature convergence')
        K=kernel(n)
    else:K=0
    hk=hadron_kernel(int(hadron[4:])) if hadron.startswith("pade") else 0
    def corr(a):
        f=gf(a);sc=W**2/(Z**2-W**2)
        return a*(K+hk)-(sc*3*f*mt**2/(8*math.sqrt(2)*math.pi**2) if top=='leading' else 0)+(.02773 if hadron=='lattice_table' else 0)
    def eq(a):return a*(1+corr(a))-tree(gf(a))
    # Wide bracket and independent fixed-point check; no numeric target is available here.
    low,high=.001,.03
    assert eq(low)<0<eq(high)
    for _ in range(75):
        mid=(low+high)/2
        if eq(mid)>0:high=mid
        else:low=mid
    a=(low+high)/2;b=.016
    for _ in range(60):b=tree(gf(b))/(1+corr(b))
    assert abs(a-b)<1e-14
    missing=[]
    if hadron=='none':missing.append('hadronic vacuum polarization')
    if hk:missing.extend(["QCD orders in continuation","timelike matching and isospin corrections"])
    if top=='none':missing.append('top contribution')
    if lepton=='none':missing.append('leptonic vacuum polarization')
    missing+=['finite electroweak remainder','higher orders and theory uncertainty']
    return dict(inv=1/a,delta_plus=corr(a),gf=gf(a),missing=missing,
        external_em_normalization=(hadron=='lattice_table'),hadron_kernel=hk,kernel_grid=n,
        kernel_audit_error=abs(K-exact) if n else None)
def write(path,data):
    tmp=path.with_name(path.name+'.tmp');tmp.write_text(json.dumps(data,indent=2,ensure_ascii=False));os.replace(tmp,path)
def main():
    parser=argparse.ArgumentParser();parser.add_argument('--hours',type=float,default=6);args=parser.parse_args()
    if not math.isfinite(args.hours) or args.hours<0:parser.error('invalid budget')
    start=time.monotonic()
    signature=hashlib.sha256(Path(__file__).read_bytes()+(p/'k04_model.json').read_bytes()).hexdigest()
    checkpoint=p/'stanje.json'
    state=json.loads(checkpoint.read_text()) if checkpoint.exists() else {}
    if state.get('signature')!=signature:state={'signature':signature,'results':{}}
    candidates=list(itertools.product(*sectors.values()))
    while time.monotonic()-start<args.hours*3600:
        todo=[m for m in candidates if '|'.join(m) not in state['results']]
        if not todo:break
        # Explore single changes from already evaluated candidates, preferring non-calibrated branches.
        prev=[tuple(k.split('|')) for k in state['results']] or [('none','none','none')]
        def priority(m):
            distance=min(sum(a!=b for a,b in zip(m,k)) for k in prev)
            return (m[2]=='lattice_table',distance,-sum(x!='none' for x in m),m)
        pick=min(todo,key=priority)
        state['results']['|'.join(pick)]=evaluate(pick);write(checkpoint,state)
    baseline=tree(1.1663788e-5)
    plus=sum(benchmark)*1e-4
    state['literature_check']={'delta_plus':plus,'delta_K04_convention':plus/(1+plus),
        'inv_conditional':(1+plus)/baseline,'status':'external SM benchmark evaluated with electromagnetic input; parameter point differs'}
    state['remaining']=len(candidates)-len(state['results'])
    state['status']='PAUSED_BUDGET' if state['remaining'] else 'OPEN_ALL_IMPLEMENTED_BRANCHES_TESTED'
    write(checkpoint,state)
    for m in ['none|none|none','integral|leading|none','integral|leading|lattice_table']:
        if m in state['results']:print(m,state['results'][m])
    print(state['literature_check'],state['status'])
if __name__=='__main__':main()
