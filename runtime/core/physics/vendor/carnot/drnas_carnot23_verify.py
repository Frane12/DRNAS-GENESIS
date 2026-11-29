#!/usr/bin/env python3
"""Independent 60-digit replay of saved witnesses; not a replay of every protocol."""
import json, mpmath as m
from pathlib import Path
m.mp.dps=60
root=Path(__file__).parent
def M(x):return m.mpf(str(x))
def H(p):return -sum(x*m.log(x) for x in p if x>0)
def h(p):return H([1-p,p])
def D(p,q):return sum(a*m.log(a/b) for a,b in zip([1-p,p],[1-q,q]) if a>0)
def logi(p):return 1/(1+m.exp(p))
def out(x):return m.nstr(x,20)
A=json.loads((root/'drnas_carnot02_results.json').read_text()); B=json.loads((root/'drnas_carnot03_results.json').read_text())
verified={}
for row in A['results'][1:]:
    a=row['best_excess'];eh,ec=M(a['eh_K']),M(a['ec_K']); ph,pc=logi(eh/600),logi(ec/300)
    diag=list(map(M,a['initial_diagonal']));
    # reconstruct initial diagonal using exact Gibbs marginals and saved p11
    z=diag[3]; diag=[1-ph-pc+z,pc-z,ph-z,z]
    if a['coherence'] is not None:
        c,d=map(M,a['coherence']);R=m.matrix([[diag[0],0,0,c],[0,diag[1],d,0],[0,d,diag[2],0],[c,0,0,diag[3]]]); eig=list(m.eigsy(R,eigvals_only=True))
    else:eig=diag
    assert min(eig)>=0
    f=[eig[k] for k in a['permutation']]; pH=f[2]+f[3];pC=f[1]+f[3]
    QH=eh*(ph-pH);QC=ec*(pC-pc);W=QH-QC;deltaI=h(pH)+h(pC)-h(ph)-h(pc);dh=D(pH,ph);dc=D(pC,pc)
    r=-QH/600+QC/300-deltaI-dh-dc;assert abs(r)<m.mpf('1e-55');assert abs(W-M(a['W_over_kB']))<m.mpf('1e-9');assert deltaI<0 and W>QH/2
    verified[row['family']]=dict(work=out(W),eta_ratio=out(W/QH),delta_I=out(deltaI),identity_residual=out(r),resource_bound_margin=out(-300*deltaI-(W-QH/2)))
a=B['best_conventional'];eh,ec=M(a['eh_K']),M(a['ec_K']);ph,pc=logi(eh/600),logi(ec/300);pm=M(a['initial_marginals'][2]);p=[(ph if i&4 else 1-ph)*(pc if i&2 else 1-pc)*(pm if i&1 else 1-pm) for i in range(8)]; f=[p[k] for k in a['permutation']];pH=sum(f[i] for i in range(8) if i&4);pC=sum(f[i] for i in range(8) if i&2);pM=sum(f[i] for i in range(8) if i&1);QH=eh*(ph-pH);QC=ec*(pC-pc);W=QH-QC;cost=300*(h(pM)-h(pm));assert abs(W-M(a['W_K']))<m.mpf('1e-9');assert W-QH/2-cost<0
verified['memory']=dict(work=out(W),reset_cost=out(cost),net_excess=out(W-QH/2-cost))
(root/'drnas_carnot23_verification.json').write_text(json.dumps(verified,indent=2)+'\n');print(json.dumps(verified,indent=2))
