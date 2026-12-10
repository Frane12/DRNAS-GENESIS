"""Evolve the phase twin through the same physical time steps as the concentrated packet."""
import argparse
from pathlib import Path
import numpy as np
from strain_tail import localized_initial,tail
import hashlib,sys
p=argparse.ArgumentParser(description=__doc__);p.add_argument('driver',type=Path);p.add_argument('source',type=Path)
p.add_argument('out',type=Path);p.add_argument('--grid',type=int,required=True)
a=p.parse_args()
src=a.driver.read_text()
assert hashlib.sha256(src.encode()).hexdigest()=="14d7ca3156144492241f60749d0ecf71cfc2c2a04191330c49ae7c73ef7a8dbc"
anchor='ir,nonlin,project,densities=g["ir"],g["nonlinear"],g["project"],g["densities"]'
changes={anchor:anchor+'\nU=localized_initial(n,U)*np.where(abs(K[0])>=5,-1,1)',
         '            row=observe(NL)':'            row=observe(NL)\n            row.update(tail(U,K,q,ir,V,row,m,z0,mu))',
         'if row["Z_over_gate"]<.90 or (a.shear and time/m>=.5-1e-10):':'if time/m>=.024-1e-10:',
         'm=3':'m=1','mu=.06':'mu=.02','if kmax>=4:':'if kmax>=1:',
         '        k=4':'        k=1','phys_sample=.005 if a.step_factor<=1 else .01':'phys_sample=.001'}
for k,v in changes.items():
    assert src.count(k)==1
    src=src.replace(k,v)
sys.argv=[str(a.driver),str(a.source),str(a.out),"--grid",str(a.grid),"--step-factor","2"]
exec(compile(src,str(a.driver),'exec'),{'tail':tail,'localized_initial':localized_initial,'__name__':'__main__'})
