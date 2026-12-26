"""Candidate full mixed bound, normalized complex Fourier Parseval convention.
Let a=||omega_L||_2, b=||omega_H||_2, X^2=a^2+b^2.
Low strain operator <= sqrt(n/3)*a: for unit e, Cauchy Schwarz
on (e.p)(e.u_p), dropping the solenoidal angular factor, cubic symmetry.
Low vorticity sup <= sqrt(2*n/3)*a by solenoidal projection and symmetry.
||S_H||_2=b/sqrt(2). Expand omega S omega, keeping all-high separate.
Mixed <= sqrt(n/3)*(a*X^2+a*a*b+2*a*b*b).
Each of a*a*b and a*b*b <= 2*X^3/(3*sqrt(3)).
Thus C_new=sqrt(n/3)*(1+2/sqrt(3)).
All-high bound unchanged. Requires convention audit before core replacement.
"""
from fractions import Fraction as F
import sys,json
sys.path.insert(0,"runtime/core")
from integration import ns62 as h
from integration import ns60
rows=[]
for N in h.TRIAD_SPLITS:
    n=(2*N+1)**3-1
    B,C=h.triad_constants(N)
    # sqrt(3)> 1732/1000; rational upper factor.
    new=ns60.sqrt_upper(F(n,3))*(1+F(2000,1732))
    if n: assert new<C
    rows.append(dict(N=N,old=str(C),candidate=str(new),high_B=str(B),ratio=str(new/C) if C else None))
print(json.dumps(dict(status="MIXED_BOUND_CANDIDATE",rows=rows,scope="analytic full mixed stretching bound in normalized Fourier convention; no core replacement or replay yet"),indent=2))
