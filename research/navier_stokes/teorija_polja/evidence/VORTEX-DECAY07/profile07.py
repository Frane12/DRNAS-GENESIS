"""Independent test of the shear scaling limit. The limit is a one-dimensional integral."""
from shear07 import solve
import numpy as np
from pathlib import Path
import json
def psi(x):
    theta=np.arange(4096)*(2*np.pi/4096)
    b=np.cos(theta)**2
    return float(x*x*np.mean(b*np.exp(-2*x**3*b/3)))
def main():
    report=[]
    for h in [10,20,40,80,160]:
        eps=1/h;nu=eps**3
        d=solve([1],nu,5*h,.025,3.*h,h)
        vals=np.array([[r['t']*eps,2*eps**2*r['Y'][0],psi(r['t']*eps)] for r in d['rows']])
        err=abs(vals[:,1]-vals[:,2])
        report.append(dict(epsilon=eps,nu=nu,M=5*h,dt=.025,max_error=float(err.max()),
              max_err_over_eps2=float(err.max()/eps**2),psi1=float(vals[40,2]),observed1=float(vals[40,1])))
    assert all(r['max_error']<1.6*r['epsilon']**2 for r in report)
    Path('profile07.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(report)
if __name__=='__main__':main()
