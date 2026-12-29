"""Directional lower bound on the two-pair part of J from signed interactions."""
import sys
import json
from pathlib import Path
import numpy as np
from align import MAC, full_spectrum, ip, read


def floor(src, record, transfer):
    run=read(src)
    assert record["file"]==transfer["file"]==run["name"]
    assert transfer["times"]==record["rk4"]["times"]
    grid=MAC(run["n"],run["nu"])
    i,j=run["hits"]
    t=run["f"]["t"]
    m,b=transfer["times"]
    r=grid.nu*grid.L[0,1,1]
    d,h=m,b-m
    den=np.sinh(r*b)
    alpha,beta=np.sinh(r*h)/den,np.sinh(r*d)/den
    w=r*(1/np.tanh(r*d)+1/np.tanh(r*h))
    # A single representative of each conjugate pair. Its squared norm
    # equals pair energy. J includes both representatives, hence the factor 2.
    def coeff(u):
        return full_spectrum(u)[:,0,[1,-1],1]
    def left(k):
        return grid.project(run["fields"][k][:3])
    A=coeff(left(0))
    X=coeff(grid.rk4(left(i-1),m-t[i-1],2))
    target=grid.rk4(left(j-1),b-t[j-1],2)
    B=coeff(target)
    norm=np.linalg.norm
    E=norm(X)**2
    J=2*w*norm(X-alpha*A-beta*B)**2
    frac=record["rk4"]["share_110"]
    np.testing.assert_allclose(J,frac*record["rk4"]["J"],atol=1e-12,rtol=0.)
    # SSPRK3 diffusion multiplier. Equivalent polynomial, evaluated separately.
    z=r*np.diff(np.r_[m,t[i:j],b])
    g=np.prod(1-z+z*z/2-z**3/6)
    p=transfer["projected_on_heat"]
    # Projection of B-replay on X. Bound by the full L2 mismatch via Parseval.
    eta=transfer["fields"]["L2"]*np.sqrt(ip(target,target)/(2*E))/g
    actual=np.vdot(X,B).real/E
    discrepancy=actual/g-(1+sum(p.values()))
    assert abs(discrepancy)<=eta+1e-13
    def conditional(s):
        return 2*w*max(0.,norm(X)*(1-beta*g*(1+s))-alpha*norm(A))**2
    selected=p["interaction_120"]+p["interaction_100"]
    other=p["other_nonlinear"]
    assert other<=0
    bounds=dict(sign_only=conditional(eta),leading=conditional(p["interaction_120"]+eta),
                both=conditional(selected+eta),all_terms=conditional(selected+other+eta))
    assert 0<bounds["sign_only"]<=bounds["leading"]<=bounds["both"]<=bounds["all_terms"]<=J+1e-13
    return dict(file=run["name"],alpha=alpha,beta=beta,w=w,g=g,E_initial=norm(A)**2,E_middle=E,
                projected_B_over_X=actual,other_projection=other,measured_error_projection=discrepancy,
                error_cap_from_measured_L2=eta,J_pairs=J,floors=bounds,
                fractions_of_J_pairs={k:v/J for k,v in bounds.items()},
                fractions_of_J_band={k:v/record["rk4"]["J"] for k,v in bounds.items()})


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    root=Path(sys.argv[3])
    def data(name):
        return json.loads((root/(name+".json")).read_text())
    out=[floor(path,data("align")[name],data(prefix+"transfer")) for path,name,prefix in
         [(sys.argv[1],"coarse",""),(sys.argv[2],"fine","half_")]]
    print(json.dumps(out,indent=2,allow_nan=False))
