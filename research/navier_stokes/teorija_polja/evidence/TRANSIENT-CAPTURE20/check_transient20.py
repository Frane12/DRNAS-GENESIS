"""Finite exact high-G rate and pulse checks; no trajectory integration."""
import argparse,json,sys
from fractions import Fraction as F
from pathlib import Path
def eps_row(e):
    nu=F(1,16);k=1/(2*e)
    Z=k*k*(1+e*e)/2
    P=k**3*e/4
    D=k*k*(1+2*e*e)
    L=k*k*(1+4*e*e)
    H=P-nu*D; y=nu*D/P
    Pnl=k**4*(1+e*e)/4; Dnl=k**3*3*e/2
    assert H>0 and y==(1+2*e*e)/2
    n=4*Pnl/P-2*P/Z-3*Dnl/D
    v=nu*(-16+2*D/Z+6*L/D)
    G=P**4/(Z**2*D**3)
    ratio=(n+v)/(Z*G)
    assert ratio>0
    return {i:str(j) for i,j in dict(eps=e,H=H,y=y,Z=Z,G=G,ratio=ratio,scaled_ratio=ratio*e*e).items()}
def engine_check(engine,out,b):
    sys.path.insert(0,str(engine))
    from finite import query
    sub=out/'finite';sub.mkdir()
    active=[F(x['H'])>0 for x in b]
    big=[F(x['ratio'])>10**8 for x in b]
    impossible=[F(x['H'])<=0 for x in b]
    a=query(sub,'active_large_relative_rate',active,big,'Active exact rational jet and Gtau/G²>100000000')
    c=query(sub,'exclusive_active_control',active,impossible,'Strictly positive and nonpositive H')
    assert [a['core']['status'],c['core']['status']]==['SAT','UNSAT']
    return [dict(scope=r['scope'],core=r['core']['status'],ns_sat=r['DRNAS_SAT'],selected=r['selected']) for r in (a,c)]
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);p.add_argument('--engine',type=Path);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=False)
    b=[eps_row(F(1,2**n)) for n in range(2,10)]
    assert all(F(x['ratio'])<F(y['ratio']) for x,y in zip(b,b[1:]))
    assert abs(F(b[-1]['scaled_ratio'])-4096)<F(1,4)
    A=[F(2**n) for n in range(1,21)]; w=[1/x**3 for x in A]
    area=sum(x*h/2 for x,h in zip(A,w)); area2=sum(x*x*h/3 for x,h in zip(A,w))
    assert area<F(1,6) and area2<F(1,3)
    r=dict(scope='FINITE_EXACT_INITIAL_DATA_AND_SCALAR_PULSE_CHECKS',rows=b,
         triangular_partial_areas=dict(L1=str(area),L2_squared=str(area2),max_G=str(max(A))))
    if a.engine:r['orchestra']=engine_check(a.engine,a.out,b)
    (a.out/'audit.json').write_text(json.dumps(r,indent=2)+'\n')
    print('TRANSIENT20 last exact row',b[-1],r.get('orchestra',''))
