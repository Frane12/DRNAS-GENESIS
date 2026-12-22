"""Finite exact amplitude control; optional existing DRNAS finite queries."""
from pathlib import Path
from fractions import Fraction as F
import argparse,json,sys
def row(k):
    nu=F(1,32);Z=F(5,8)*k**2; P=F(1,8)*k**3; D=F(3,2)*k**2; L=F(3)*k**2
    Pnl=F(5,16)*k**4; Dnl=F(3,4)*k**3
    # L= (a²+b²+8c²)/2 = 2 for c=1/2.
    L=2*k**2
    n=4*Pnl/P-2*P/Z-3*Dnl/D
    v=nu*(-16+2*D/Z+6*L/D)
    H=P-nu*D; G=P**4/(Z**2*D**3)
    assert n==F(81,10)*k and v==-F(1,10) and H>0
    f=1-abs(n+v)/(abs(n)+abs(v))
    assert f==F(2,81*k+1)
    return {i:str(j) for i,j in dict(k=k,Z=Z,H=H,G=G,n=n,v=v,f=f).items()}
def engine_check(engine,out,bank):
    sys.path.insert(0,str(engine))
    from common import nhc
    import nemesis
    from finite import query
    # Difference from κ=1: η(κ)>=η(1) would require −81(κ−1)>=0.
    task=dict(kind='nonnegative',n=1,box=[['1','4']],polynomial=[['81',[0]],['-81',[1]]])
    cert,mode,n=nemesis.challenge('reasoning',task,budget=64,seconds=1)
    assert cert and cert['status']=='CERTIFIED_COUNTEREXAMPLE'
    proven=nhc.assess('reasoning',task,[cert],seconds=4);assert proven['status']=='PASS'
    sub=out/'finite';sub.mkdir()
    active=[F(r['H'])>0 for r in bank]
    decreased=[F(r['f'])<F(bank[0]['f']) for r in bank]
    increased=[F(r['f'])>F(bank[0]['f']) for r in bank]
    a=query(sub,'active_smaller_cancellation',active,decreased,'Active scalar amplitude catalogue eta(k)<eta(1)')
    b=query(sub,'active_larger_cancellation',active,increased,'Active scalar amplitude catalogue eta(k)>eta(1)')
    assert [a['core']['status'],b['core']['status']]==['SAT','UNSAT']
    return dict(nemesis=mode,independent_NHC=proven['status'],witness=cert['proof']['point'],
     finite=[dict(scope=x['scope'],core=x['core']['status'],NS_SAT=x['DRNAS_SAT'],selected=x['selected']) for x in [a,b]])
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=Path);p.add_argument('--engine',type=Path);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=False)
    b=[row(k) for k in (1,2,4)]
    assert [r['f'] for r in b]==['1/41','2/163','2/325']
    r=dict(scope='FINITE_EXACT_INITIAL_DATA_FAMILY_NO_DNS',rows=b)
    if a.engine:r['orchestra']=engine_check(a.engine,a.out,b)
    (a.out/'audit.json').write_text(json.dumps(r,indent=2)+'\n');print(r)
