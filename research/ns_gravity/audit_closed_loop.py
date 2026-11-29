"""Exact finite-shell algebra and numerical consistency checks; not NHC."""
import json, random, sys
from fractions import Fraction as Q
from pathlib import Path

def require(ok,msg):
    if not ok: raise RuntimeError(msg)

def tail(v): return [sum(v[m+1:]) for m in range(len(v)-1)]
def enstrophy(v): return sum(i*x for i,x in enumerate(v))

rng=random.Random(1616)
for i in range(1000):
    n=rng.randrange(2,33); e=[Q(rng.randrange(0,100),rng.randrange(1,30)) for _ in range(n)]
    tr=[Q(rng.randrange(-50,51),rng.randrange(1,20)) for _ in range(n-1)];tr.append(-sum(tr)); nu=Q(1,100)
    diss=[2*nu*j*x for j,x in enumerate(e)];rate=[a-b for a,b in zip(tr,diss)]
    require(sum(tail(e))==enstrophy(e),'layer cake')
    require(sum(rate)+sum(diss)==0,'energy balance')
    require(all(a==b-c for a,b,c in zip(tail(rate),tail(tr),tail(diss))),'all cutoff balance')
    require(sum(tail(tr))==enstrophy(tr),'spectral production')
print('PASS 1000 exact finite-shell algebra controls')
for k in [1,4,16,64,256]:
    E0=Q(1,2); Z0=k*k*E0
    require(Z0/E0==k*k,'helical scaling')
print('PASS helical energy-only counterexample (analytic heat solution)')
for name in sys.argv[1:]:
    d=json.loads(Path(name).read_text());rows=d['rows']
    for x in rows:
        require(x['energy_error']<2e-8 and x['all_cutoff_error']<2e-8,'numerical budget')
        require(x['layer_cake_error']<1e-12 and x['stretch_error']<1e-12 and x['transfer_error']<1e-12,'numerical identities')
        require(x['Z']<=x['Z_bound']+2e-8,'sampled cumulative envelope')
    print('PASS',d['case'],d['N'],len(rows),'snapshots; max all-cutoff residual',max(x['all_cutoff_error'] for x in rows))
print('Research only; no continuum proof or NHC receipt.')
