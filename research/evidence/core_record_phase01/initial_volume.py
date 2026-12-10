"""Exact effective strain volume from the Fourier series of S:S."""
from collections import defaultdict
from fractions import Fraction as F
import json
from pathlib import Path
import sys
from localized import coefficients

def volume(m,h,flip=False):
    den,U=coefficients(m,h)
    if flip:
        U={k:tuple(-x for x in v) if abs(k[0])>=5 else v for k,v in U.items()}
    modes=[]
    for k,u in U.items():
        # Entries of 2*den*S; store symmetric components once.
        s=tuple(-(k[j]*u[i]+k[i]*u[j]) for i,j in ((0,0),(1,1),(2,2),(0,1),(0,2),(1,2)))
        modes.append((k,s))
    power=defaultdict(int)
    for i,((x,y,z),s) in enumerate(modes):
        for j in range(i+1):
            (a,b,c),r=modes[j]
            term=s[0]*r[0]+s[1]*r[1]+s[2]*r[2]+2*(s[3]*r[3]+s[4]*r[4]+s[5]*r[5])
            power[x+a,y+b,z+c]+=term if i==j else 2*term
    assert all(v==power[-a,-b,-c] for (a,b,c),v in list(power.items()))
    return F(power[0,0,0]**2,sum(v*v for v in power.values()))
if __name__=="__main__":
    result={}
    for h in (0,1,2):
        v=volume(5,h)
        result[str(h)]={"effective_fraction":str(v),"decimal":float(v)}
    v=volume(5,2,True)
    result["phase_twin"]={"effective_fraction":str(v),"decimal":float(v)}
    print(json.dumps(result,indent=2))
    if len(sys.argv)>1:Path(sys.argv[1]).write_text(json.dumps(result,indent=2)+"\n")
