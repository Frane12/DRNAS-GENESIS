"""Weighted angular audit, not a full mixed-triad inequality."""
from fractions import Fraction as F
from collections import Counter
import json,sys
N=int(sys.argv[1]);K=32
# Shell counts and second moment by signed permutation symmetry.
counts=Counter()
for i in range(K+1):
    for j in range(K+1):
        for k in range(K+1):
            if max(i,j,k)<=N:continue
            counts[i*i+j*j+k*k]+=(2 if i else 1)*(2 if j else 1)*(2 if k else 1)
rows=[]
for power in (0,1,2):
    # Round each positive shell contribution upward; exact angular factor.
    S=sum((F(n,s**power) for s,n in counts.items()),F(0))
    rows.append(dict(power=power,scalar_upper=str(S),angular_exact=str(F(2,3)*S)))
# Same exterior estimate as ns62.triad_constants, with cubic symmetry
# applied to the entire infinite lattice exterior, not to an arbitrary subset.
tail=F(88,7)/(K+F(1,2))*(1+F(1,K+1))**4
S=F(rows[-1]["scalar_upper"])
print(json.dumps(dict(status="WEIGHTED_SYMMETRY_BOUND",N=N,K=K,rows=rows,
    exterior_scalar_upper=str(tail),exterior_angular_upper=str(F(2,3)*tail),
    total_angular_upper=str(F(2,3)*(S+tail)),
    scope="radial weights on complete signed-permutation invariant shells; not shifted convolution weights or full mixed C_N"),indent=2))
