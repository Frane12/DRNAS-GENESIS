"""Reproduce targeted search for a rational witness outside the 0.9 guarantee."""
import numpy as np,json
from extend_action import hessian,direction_blocks
from fractions import Fraction as Q
from audit_extension import exact_hessian
from audit_repair import block,pd,quadratic,null_vectors,psd2
from pathlib import Path
ROOT=Path(__file__).resolve().parent
r=json.loads((ROOT/'results_0_9.json').read_text())['selected'];m=dict(r,power=2);rng=np.random.default_rng(902710);c=list(map(Q,r['coefficients']));a=Q(r['a']);root=Q(r['root'])
for i in range(100000):
    v=rng.integers(-12,13,8);bg=[Q(int(x),12) for x in v];norm=sum(x*x for x in bg)
    if not 1<norm<=Q(3,2):continue
    p,q=[Q(int(x),5) for x in rng.integers(-5,6,2)];d=1+p*p+q*q;n=[(1-p*p-q*q)/d,2*p/d,2*q/d]
    mat=hessian(np.array([float(x) for x in bg]).reshape(2,4),m);energy=min(np.linalg.eigvalsh(mat[np.ix_([0,4],[0,4])])[0],np.linalg.eigvalsh(-mat[np.ix_([1,2,3,5,6,7],[1,2,3,5,6,7])])[0]);K,B,G=direction_blocks(mat,np.array([float(x) for x in n]));nn=np.linalg.eigvalsh(K+B-G)[0]
    if energy>.02 and nn<-.0001:
        H=exact_hessian(bg,c,a,root,2);N=quadratic(H,null_vectors(n,1));assert pd(block(H,[0,4])) and pd(block(H,[1,2,3,5,6,7],-1)) and not psd2(N)
        ev=np.linalg.eigvals(np.block([[np.zeros((2,2)),np.eye(2)],[np.linalg.solve(K,G),np.linalg.solve(K,B)]]));print(json.dumps({'background':list(map(str,bg)),'direction':list(map(str,n)),'sign':1,'norm_squared':str(norm),'null_matrix':[[str(y) for y in row] for row in N],'speed_numeric':float(max(abs(ev.real)))},indent=2));break
else:print(json.dumps({'status':'UNKNOWN'}))
