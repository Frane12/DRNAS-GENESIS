"""Exact lower bound on stored mixed coefficient map by selected columns,
dyadic quantization with explicit norm error, and integer Bareiss pivots.
Only raw stored polynomial coefficients, not the continuum/solenoidal quotient."""
import numpy as np, scipy.linalg as la, math, json, hashlib, sys
from pathlib import Path
from fractions import Fraction as Q
p=Path('/tmp/ab2/raw/count/holds/11_5_0.npz');M={n:h for h,n in (s.split('  ',1)for s in Path('/tmp/ab2/manifest').read_text().splitlines())};sha=hashlib.sha256(p.read_bytes()).hexdigest();assert sha==M['count/holds/'+p.name]
z=np.load(p,allow_pickle=False);names={f:{} for f in ('Xb','Xc')}
for n in z.files:
 f,i,j=n.rsplit('_',2)
 if f in names:names[f][int(i),int(j)]=z[n]
A=[];offsets=[]
for m in sorted(set(names['Xb'])|set(names['Xc'])):
 x,y=names['Xb'].get(m),names['Xc'].get(m);a=x if x is not None else y;w=np.concatenate([x if x is not None else np.zeros_like(a),y if y is not None else np.zeros_like(a)],0).reshape(96,-1);A.extend((w.real,w.imag));offsets.extend([(m,'real',w.shape[1]),(m,'imag',w.shape[1])])
A=np.concatenate(A,1).astype(np.float64);print('full shape',A.shape,flush=True)
# Select without altering the data. A*A^T dominates every selected column Gram.
_,_,idx=la.qr(A,mode='economic',pivoting=True,check_finite=True);idx=idx[:96];U=A[:,idx];s=np.linalg.svd(U,compute_uv=False);print('selected smin',s[-1],flush=True)
B=np.rint(np.ldexp(U,60)).astype(np.int64);assert np.max(np.abs(B))<2**53
# Rounding is exact for scaled binary32 values; error <= 1/2 unit in each entry.
assert np.max(np.abs(np.ldexp(U,60)-B))<=.5
err=Q(U.size,2**61) # entrywise L1 >= Frobenius >= operator norm
# Strict candidate lower singular value of quantized matrix from exact integer Gram.
exp=math.floor(math.log2(float(s[-1])/2));sigma=Q(2)**exp;threshold=sigma*sigma*2**120;assert threshold.denominator==1
G=(B.astype(object)@B.astype(object).T).tolist();n=len(G);threshold=int(threshold)
for i in range(n):G[i][i]-=threshold
prev=1;num_pos=0;min_bits=10**9
# Bareiss symmetric fraction-free elimination; each leading principal minor
# is the next pivot, and all are positive iff the symmetric matrix is PD.
for k in range(n):
 pivot=int(G[k][k]);assert pivot>0,(k,pivot);num_pos+=1;min_bits=min(min_bits,pivot.bit_length())
 for i in range(k+1,n):
  for j in range(i,n):
   v=int(G[i][j])*pivot-int(G[i][k])*int(G[k][j]);q,r=divmod(v,prev);assert r==0;G[i][j]=G[j][i]=q
 prev=pivot
 if k%16==0:print('positive pivots',num_pos,flush=True)
lo=sigma-err;assert lo>0
result={'cell':'11_5_0','sha256':sha,'all_columns':A.shape[1],'selected_columns':idx.tolist(),'selected_smin_float':float(s[-1]),'exact_positive_pivots':num_pos,'quantization_exponent':-60,'quantization_operator_error_upper':str(err),'certified_smin_lower_exact':str(lo),'certified_smin_lower':float(lo),'weighted_lower_r_ge_100':float(10*lo),'note':'Actual stored polynomial mixed coefficient operator only: no continuum coercivity, no exact solenoidal quotient, no B.41 proof.'}
Path('/tmp/ab2/cert_gram.json').write_text(json.dumps(result,indent=2));print(json.dumps({k:v for k,v in result.items() if k!='selected_columns'},indent=2))
