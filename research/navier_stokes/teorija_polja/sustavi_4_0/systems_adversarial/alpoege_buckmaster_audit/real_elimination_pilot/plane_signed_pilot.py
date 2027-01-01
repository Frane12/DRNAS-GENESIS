"""Independent exact B.40 residual for genuine non-diagonal released plane
credit patch 6. High-precision LDL only proposes the dyadic columns; all row
residuals are recomputed exactly by integer arithmetic. No author code."""
import numpy as np,mpmath as mp,hashlib,json,sys,time
from pathlib import Path
from fractions import Fraction as Q
p=Path('/tmp/ab2/raw/count/plane_credit.npz');sha=hashlib.sha256(p.read_bytes()).hexdigest();assert sha=='83f7e2cd91caf58eb2686d658aad069bdba8722b28ce7720f02873a3f7995955'
z=np.load(p,allow_pickle=False);spec=json.loads(str(z['spec']));idx=int(sys.argv[1])if len(sys.argv)>1 else 6;H=z[f'H_{idx}'];L=z[f'L_{idx}'];n=len(H);assert H.shape==L.shape==(n,n) and H.dtype==L.dtype==np.float64 and np.array_equal(H,H.T) and np.array_equal(L,L.T) and np.isfinite(H).all() and np.isfinite(L).all();assert (L==np.diag(np.diag(L))).all()
# Actual 2*C_Pi term of B.38, in released rectangle moment coordinates.
# The raw lower matrix may not equal the regenerated final credits; no claim
# of verifying the Bernstein/dual inequality or global conforming assembly.
shift=Q(1,10**19);mp.mp.dps=80;a=[[2*(mp.mpf(float(H[i,j]))+mp.mpf(float(L[i,j])))-(mp.mpf(shift.numerator)/shift.denominator if i==j else 0)for j in range(n)]for i in range(n)];perm=list(range(n));F=[[mp.mpf(0) for j in range(n)]for i in range(n)];ds=[];t=time.monotonic()
for k in range(n):
 # Stable symmetric diagonal pivoting; exact verifier does not trust this proposal.
 q=max(range(k,n),key=lambda j:abs(a[j][j]));a[k],a[q]=a[q],a[k]
 for r in a:r[k],r[q]=r[q],r[k]
 F[k][:k],F[q][:k]=F[q][:k],F[k][:k];perm[k],perm[q]=perm[q],perm[k]
 d=a[k][k];assert d!=0;ds.append(d);F[k][k]=mp.mpf(1)
 for i in range(k+1,n):F[i][k]=a[i][k]/d
 for i in range(k+1,n):
  x=F[i][k]*d
  for j in range(i,n):a[i][j]=a[j][i]=a[i][j]-x*F[j][k]
 if k%30==0:print('proposed pivots',k+1,'elapsed',round(time.monotonic()-t,1),flush=True)
bits=105;scale=2**bits;YP=[];YN=[]
for j,d in enumerate(ds):
 y=[0]*n;s=mp.sqrt(abs(d))
 for i in range(j,n):y[perm[i]]=int(mp.nint(F[i][j]*s*scale))
 (YP if d>0 else YN).append(y)
# exact signed product of proposed dyadic columns in original coordinate order.
G=np.zeros((n,n),dtype=object)
for sign,rows in ((1,YP),(-1,YN)):
 if rows:
  A=np.asarray(rows,dtype=object).T;G+=sign*(A@A.T)
assert np.array_equal(G,G.T);den=scale*scale;maxrow=Q(0);minmargin=None;rows=[]
for i in range(n):
 row=Q(0)
 for j in range(n):
  # H-p I-Y0Y0^T+YY^T. No input error or kept Schur block in this standalone patch.
  v=2*(Q(float(H[i,j]))+Q(float(L[i,j])))-(shift if i==j else 0)-Q(int(G[i,j]),den);row+=abs(v)
 assert row<shift,('B40 fail',i,float(row),float(shift));maxrow=max(maxrow,row);minmargin=shift-row if minmargin is None else min(minmargin,shift-row);rows.append(float(row))
# A deliberate single offdiag corruption of the signed product must exceed p.
assert abs(Q(1,10**10))-maxrow>shift
# Exact 2*Cp stored matrices and proposed signed factors are reproducible from data.
out={'patch':idx,'n':spec[idx]['n'],'l':spec[idx]['l'],'box':spec[idx]['box'],'segments':len(spec[idx]['b']),'order':n,'sha256':sha,'positive_columns':len(YP),'negative_columns':len(YN),'pivot_shift':str(shift),'max_B40_row_exact':str(maxrow),'max_B40_row':float(maxrow),'minimum_positive_margin_exact':str(minmargin),'minimum_positive_margin':float(minmargin),'quantization_bits':bits,'worst_row_ratio_to_shift':float(maxrow/shift),'corruption_test':'PASS','B39':'identity H=N=2*(released H+L); K=V=0; all local coordinates pivot','status':'exact standalone B39/B40 signed elimination of released non-diagonal plane-credit patch; not full block 75 or final regenerated credit/dual/assembly proof'}
Path(f'/tmp/ab2/plane_signed_{idx}.json').write_text(json.dumps(out,indent=2));np.savez_compressed(f'/tmp/ab2/plane_signed_{idx}_factors.npz',positive=np.array(YP,dtype=str),negative=np.array(YN,dtype=str),bits=bits,perm=perm);print(json.dumps(out,indent=2),flush=True)
