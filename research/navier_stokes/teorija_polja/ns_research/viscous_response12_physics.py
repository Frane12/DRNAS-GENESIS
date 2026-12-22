"""Finite exact geometry witnesses; no PDE stepping; optional finite CORE/SAT catalogue check."""
import argparse,json,sys
from fractions import Fraction as F
from pathlib import Path

def run(out):
    # Constant affine core M = grad u, alpha=a, Omega aligned with omega.
    a=F(3,5); spin=F(2,7)
    M=((-a/2,-spin,F(0)),(spin,-a/2,F(0)),(F(0),F(0),a))
    w=(M[2][1]-M[1][2],M[0][2]-M[2][0],M[1][0]-M[0][1])
    S=tuple(tuple((M[i][j]+M[j][i])/2 for j in range(3)) for i in range(3))
    sw=tuple(sum(x*y for x,y in zip(row,w)) for row in S)
    b=sum(x*y for x,y in zip(w,sw))
    assert w==(0,0,2*spin) and sw==tuple(a*x for x in w)
    assert b==4*a*spin*spin>0 and (sum(M[i][i] for i in range(3))==0)
    # Affine jet all spatial derivatives of curl and Sω vanish.
    # Three exact checkpoints for finite trigonometric quadrature are not needed:
    # four roots of unity integrate every relevant Fourier mode in each variable.
    c=(1,0,-1,0);s=(0,1,0,-1)
    B=sum(F(c[y]*(-c[x]-2*s[(x+y)%4])*(-s[x]+c[(x+y)%4]),16)
          for x in range(4) for y in range(4))
    N1=sum(F(-2*(c[x]+4*s[(x+y)%4])*c[y]*(-s[x]+c[(x+y)%4]),16)
          for x in range(4) for y in range(4))
    assert B==F(1,4) and N1==F(3,2)
    # Angular and magnitude stocks add exactly, independently of gauge for xi.
    W=(F(3),F(4),F(0));r=F(5);xi=tuple(x/r for x in W)
    mag=ang=allstock=F(0)
    for G in ((F(1),F(3),F(-2)),(F(-2),F(7),F(1)),(F(0),F(1),F(4))):
        g=sum(x*y for x,y in zip(xi,G)); C=tuple((x-g*y)/r for x,y in zip(G,xi))
        assert sum(x*y for x,y in zip(xi,C))==0
        mag+=g*g;ang+=r*r*sum(x*x for x in C)
        allstock+=sum(x*x for x in G)
    assert mag+ang==allstock
    # Positive near excess can exist only below response saturation
    # within the independently given |B_n|≤C K Z sqrt(M1) envelope.
    for i in range(21):
        eta=F(i,10); upper=eta-eta*eta
        assert max(0,upper)==eta*max(0,1-eta)
    rec=dict(scope='FINITE_EXACT_RATIONAL_WITNESSES_NO_NEW_SAT_SEARCH',
      affine=dict(alpha=str(a),omega=list(map(str,w)),stretching=str(b),grad_omega='0',material_grad_omega_prime='0'),
      seed_periodic_mean_B=str(B),seed_periodic_mean_inviscid_M1_prime=str(N1),
      gradient_stock_example=dict(magnitude=str(mag),direction=str(ang),total=str(allstock)),
      saturation_identity='max(0,eta−eta²)=eta(1−eta)_+')
    if out:
        out.mkdir(parents=True,exist_ok=False)
        (out/'viscous-response-exact.json').write_text(json.dumps(rec,indent=2)+'\n')
    print('VISCOUS-RESPONSE12',rec)
def run_sat(out,engine):
    from local_temporal12 import seed,scale,leaky_coeff,near_sum
    sys.path.insert(0,str(engine))
    from finite import query
    directory=out/'finite-core';directory.mkdir()
    rows=[]
    for i in range(90):
        v,N=seed(i)
        if N not in (1,3):continue
        u={scale(3//N,k):w for k,w in v.items()}
        a,h=leaky_coeff(u,3);lo,hi=near_sum(a,F(1,6))
        assert lo<=hi
        rows.append(dict(seed=i,discarded=len(h),lo=str(lo),hi=str(hi),positive=lo>0,negative=hi<0))
    assert len(rows)==60
    (directory/'catalog.json').write_text(json.dumps(dict(cutoff=3,radius='1/6',scope='FINITE_CATALOG_ONLY',rows=rows),indent=2)+'\n')
    valid=[r['discarded']>0 for r in rows]
    pos=[r['positive'] for r in rows];neg=[r['negative'] for r in rows]
    p=query(directory,'positive_leakage',valid,pos,'Exact rational lower bound on near derivative leakage >0')
    n=query(directory,'negative_leakage',valid,neg,'Exact rational upper bound on near derivative leakage <0')
    x=query(directory,'impossible_both',pos,neg,'One exact interval strictly positive and strictly negative simultaneously')
    assert all(r['scope']=='FINITE_CATALOG_ONLY' for r in (p,n,x))
    assert [r['core']['status'] for r in (p,n,x)]==['SAT','SAT','UNSAT']
    summary=dict(scope='FINITE_CATALOG_ONLY',statuses={r['name']:r['core']['status'] for r in (p,n,x)},
       positive_seed=rows[p['selected']]['seed'],negative_seed=rows[n['selected']]['seed'])
    (directory/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print('VISCOUS-RESPONSE12 CORE',summary)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path);p.add_argument('--sat',action='store_true');p.add_argument('--sat-engine',type=Path,default=Path(__file__).parent/'engine');a=p.parse_args()
    if a.sat and a.out is None:p.error('--sat requires --out')
    run(a.out)
    if a.sat:run_sat(a.out,a.sat_engine)
