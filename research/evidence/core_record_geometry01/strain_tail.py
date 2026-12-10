"""Measure the positive Betchov tail with a fixed, initial RMS reference rate."""
import math
from pathlib import Path
import numpy as np
from replay import strain

def tail(U,K,q,ir,V,row,m,z0,nu):
    S=m*strain(U,K,ir)
    norm2=np.sum(S*S,axis=(-1,-2))
    determinant=-4*np.linalg.det(S)
    rate=np.divide(determinant,norm2,out=np.zeros_like(norm2),where=norm2>0)
    z=row['Z']; p=row['Q']; zinit=z0*m*m
    assert abs(V*float(norm2.mean())-z)<1.e-9*z
    assert abs(V*float(determinant.mean())-row['W'])<1.e-8*max(1.,nu*p,abs(row['W']))
    pos=V*float(np.maximum(determinant,0.).mean())
    neg=V*float(np.maximum(-determinant,0.).mean())
    weighted=V*float(np.sum(norm2,where=determinant>0))/norm2.size/z
    norm6sq=(V*float((norm2**3).mean()))**(1/3)
    b0=math.sqrt(zinit/V)*z/zinit*(1+max(0.,math.log(z/zinit)))
    result=dict(det_positive=pos,det_negative=neg,two_positive_weight=weighted,b_ref=b0)
    for factor in (.5,1.,2.,4.):
        threshold=factor*b0
        high=np.maximum(rate-threshold,0.)
        direct=V*float((norm2*high).mean())
        holder=(V*float((high**1.5).mean()))**(2/3)*norm6sq
        assert direct<=holder+1.e-10*max(1.,holder)
        assert row['W']<=threshold*z+direct+1.e-9*max(1.,abs(row['W']),threshold*z)
        tag={.5:'half',1.:'one',2.:'two',4.:'four'}[factor]
        result['tail_'+tag]=direct/(nu*p)
        result['holder_'+tag]=holder/(nu*p)
    return result

def localized_initial(n,template):
    from localized import coefficients,dot
    den,coeff=coefficients(5,2)
    raw=sum(dot(u,u) for u in coeff.values())/(2*den*den)
    scale=math.sqrt((309/25)/raw)*n**3/den
    U=np.zeros_like(template)
    for (i,j,k),u in coeff.items():
        assert max(abs(i),abs(j),abs(k))<n/3
        if k>=0: U[:,i%n,j%n,k]=1j*scale*np.array(u)
    return U

if __name__=="__main__":
    import argparse,hashlib,sys
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('driver',type=Path);p.add_argument('source',type=Path);p.add_argument('out',type=Path)
    p.add_argument('--grid',type=int,required=True);p.add_argument('--step-factor',type=float,default=2.)
    p.add_argument("--nu",type=float,default=.02);p.add_argument("--end",type=float,default=.60)
    p.add_argument("--localized",action="store_true")
    a=p.parse_args()
    assert a.nu>0 and a.end>0
    src=a.driver.read_text()
    assert hashlib.sha256(src.encode()).hexdigest()=="14d7ca3156144492241f60749d0ecf71cfc2c2a04191330c49ae7c73ef7a8dbc"
    changes={'            row=observe(NL)':'            row=observe(NL)\n            row.update(tail(U,K,q,ir,V,row,m,z0,physical_nu))',
             'if row["Z_over_gate"]<.90 or (a.shear and time/m>=.5-1e-10):':'if time/m>=stop_time-1e-10:', 'mu=.06':'mu=3*physical_nu'}
    if a.localized:
        anchor='ir,nonlin,project,densities=g["ir"],g["nonlinear"],g["project"],g["densities"]'
        changes.update({anchor:anchor+'\nU=localized_initial(n,U)', 'm=3':'m=1',
                        'mu=.06':'mu=physical_nu','if kmax>=4:':'if kmax>=1:',
                        '        k=4':'        k=1',
                        'phys_sample=.005 if a.step_factor<=1 else .01':'phys_sample=.001'})
    for prev,new in changes.items():
        assert src.count(prev)==1
        src=src.replace(prev,new)
    sys.argv=[str(a.driver),str(a.source),str(a.out),"--grid",str(a.grid),"--step-factor",str(a.step_factor)]
    exec(compile(src,str(a.driver),'exec'),{'tail':tail,'physical_nu':a.nu,'localized_initial':localized_initial,'stop_time':a.end,'__name__':'__main__'})
