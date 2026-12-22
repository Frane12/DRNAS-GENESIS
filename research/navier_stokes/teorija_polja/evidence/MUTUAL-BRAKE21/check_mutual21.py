"""Finite exact shared-positive G-derivative checks; no evolution."""
from pathlib import Path
from fractions import Fraction as F
import argparse,json,sys
def row(c):
    nu=F(1,32); x=c*c
    Z=(1+x)/2; P=c/4; D=1+2*x; L=1+4*x
    H=P-nu*D; n=4*(1+x)/c-2*P/Z-3*(3*c/2)/D
    v=nu*(-16+2*D/Z+6*L/D)
    G=P**4/(Z**2*D**3)
    assert H>0
    return {k:str(x) for k,x in dict(c=c,Z=Z,P=P,D=D,L=L,H=H,n=n,v=v,G=G).items()}
def run_engine(engine,out,b):
    sys.path.insert(0,str(engine))
    from common import nhc
    import nemesis
    from finite import query
    task=dict(kind='nonnegative',n=1,box=[['1/4','4']],polynomial=[['24',[0]],['8',[1]],['-32',[2]]])
    cert,mode,n=nemesis.challenge('reasoning',task,budget=64,seconds=1)
    assert cert and cert['status']=='CERTIFIED_COUNTEREXAMPLE'
    rr=nhc.assess('reasoning',task,[cert],seconds=4);assert rr['status']=='PASS'
    sub=out/'finite';sub.mkdir()
    flow=[F(x['H'])>0 and F(x['n'])>0 for x in b]
    vpos=[F(x['v'])>0 for x in b]; vneg=[F(x['v'])<0 for x in b]
    tests=[query(sub,'joint_positive',flow,vpos,'H>0 and nonlinear and viscous log G contributions both positive'),
           query(sub,'contradict_vsign',vpos,vneg,'Opposite strict viscous signs simultaneously')]
    assert [r['core']['status'] for r in tests]==['SAT','UNSAT']
    return dict(nemesis=mode,NHC=rr['status'],witness=cert['proof']['point'],
      checks=[dict(scope=x['scope'],core=x['core']['status'],NS_SAT=x['DRNAS_SAT'],selected=x['selected']) for x in tests])
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);p.add_argument('--engine',type=Path);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=False)
    b=[row(c) for c in map(F,['1/2','1','2'])]
    j=b[-1];assert (j['H'],j['n'],j['v'])==('7/32','43/5','19/240')
    d=dict(scope='FINITE_EXACT_INITIAL_DATA_CHECK_NO_DNS',catalogue=b)
    if a.engine:d['orchestra']=run_engine(a.engine,a.out,b)
    (a.out/'audit.json').write_text(json.dumps(d,indent=2)+'\n');print(d)
