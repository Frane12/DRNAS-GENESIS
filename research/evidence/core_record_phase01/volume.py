"""Measure effective strain volume on the region with two positive strain eigenvalues."""
import argparse
import hashlib
import math
from pathlib import Path
import numpy as np
from replay import strain
from strain_tail import localized_initial

def volume(U,K,ir,V,row,m,z0,nu):
    S=m*strain(U,K,ir)
    v=np.sum(S*S,axis=(-1,-2))
    determinant=-4*np.linalg.det(S)
    plus=determinant>0
    z=row['Z'];zp=V*float((v*plus).mean())
    l4=V*float((v*v).mean());l4pos=V*float((v*v*plus).mean())
    vplus=zp*zp/l4pos if l4pos else 0.
    frac=zp/z
    L=1+max(0.,math.log(z/(z0*m*m)))
    detc=4/(3*math.sqrt(6))
    cost=detc*math.sqrt(zp*l4pos)
    neg=V*float(np.maximum(-determinant,0.).mean())
    assert row['W']<=cost-neg+1e-8*max(1.,cost,neg)
    radius=2*(z/(z0*m*m))**(1/3)*L**(2/3)
    low=m*strain(U*(m*m*sum(k*k for k in K)<=radius*radius),K,ir)
    high=S-low
    low2=np.einsum('...ij,...jk->...ik',low,low)
    high2=np.einsum('...ij,...jk->...ik',high,high)
    lll=-4*V*float(np.linalg.det(low).mean())
    llh=-4*V*float(np.sum(low2*high,axis=(-1,-2)).mean())
    lhh=-4*V*float(np.sum(low*high2,axis=(-1,-2)).mean())
    high_det=-4*np.linalg.det(high)
    hhh=V*float(high_det.mean())
    assert abs(lll+llh+lhh+hhh-row['W'])<1e-8*max(1.,abs(row['W']),nu*row['Q'])
    nh=np.sum(high*high,axis=(-1,-2))
    act=high_det>0
    zhp=V*float((nh*act).mean())
    fourth=V*float((nh*nh*act).mean())
    eff=zhp**2/fourth if fourth else 0.
    h_indicator=(zhp/z)**3/(z*eff*L**2) if eff else 0.
    return dict(LLL=lll,LLH=llh,LHH=lhh,HHH=hhh,HHH_over_vis=hhh/(nu*row['Q']),
                high_fraction=zhp/z,high_positive_effective_volume_over_V=eff/V,
                high_indicator=h_indicator,V4_over_V=z*z/(V*l4),V4plus_over_V=vplus/V,fplus=frac,
                volume_indicator=frac**3/(vplus*z*L**2) if vplus else 0.,
                volume_upper_versus_vis=(cost-neg)/(nu*row['Q']))

if __name__=="__main__":
    import sys
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('driver',type=Path);p.add_argument('source',type=Path)
    p.add_argument('out',type=Path);p.add_argument('--grid',type=int,required=True)
    p.add_argument('--localized',action='store_true');p.add_argument('--end',type=float,required=True)
    a=p.parse_args()
    src=a.driver.read_text()
    assert hashlib.sha256(src.encode()).hexdigest()=="14d7ca3156144492241f60749d0ecf71cfc2c2a04191330c49ae7c73ef7a8dbc"
    changes={'            row=observe(NL)':'            row=observe(NL)\n            row.update(volume(U,K,ir,V,row,m,z0,.02))',
             'if row["Z_over_gate"]<.90 or (a.shear and time/m>=.5-1e-10):':'if time/m>=end_time-1e-10:'}
    if a.localized:
        anchor='ir,nonlin,project,densities=g["ir"],g["nonlinear"],g["project"],g["densities"]'
        changes.update({anchor:anchor+'\nU=localized_initial(n,U)','m=3':'m=1','mu=.06':'mu=.02',
            'if kmax>=4:':'if kmax>=1:','        k=4':'        k=1',
            'phys_sample=.005 if a.step_factor<=1 else .01':'phys_sample=.001'})
    for k,v in changes.items():
        assert src.count(k)==1
        src=src.replace(k,v)
    sys.argv=[str(a.driver),str(a.source),str(a.out),"--grid",str(a.grid),"--step-factor","2"]
    exec(compile(src,str(a.driver),'exec'),{'volume':volume,'end_time':a.end,'localized_initial':localized_initial,'__name__':'__main__'})
