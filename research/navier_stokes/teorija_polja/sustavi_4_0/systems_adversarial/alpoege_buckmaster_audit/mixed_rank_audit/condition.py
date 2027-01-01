import json,numpy as np,glob,hashlib
from pathlib import Path
D=json.load(open('/tmp/ab2/raw/count/cells.json'))['cells'];ids={tuple(x['id']):x for x in D};M={n:h for h,n in (s.split('  ',1)for s in Path('/tmp/ab2/manifest').read_text().splitlines())}
G={f:np.zeros((n,n)) for f,n in [('b',48),('Xb',48),('Xc',48),('mixed',96)]};out=[]
for p in sorted(Path('/tmp/ab2/raw/count/holds').glob('*.npz')):
 sha=hashlib.sha256(p.read_bytes()).hexdigest();assert sha==M['count/holds/'+p.name];z=np.load(p);names={f:{} for f in ('b','Xb','Xc')};cell=ids[tuple(map(int,p.stem.split('_')))];box=tuple(map(float.fromhex,cell['box']));rec={'cell':p.stem,'box':box}
 for n in z.files:
  f,i,j=n.rsplit('_',2);names[f][int(i),int(j)]=z[n]
 def accumulate(f,A):
  # local singular values via SVD rather than squaring the condition number.
  s=np.linalg.svd(A,compute_uv=False);rec[f]={'smax':float(s[0]),'smin':float(s[-1]),'cond':float(s[0]/s[-1]) if s[-1]>0 else None};G[f][:]+=A@A.T
 for f,d in names.items():
  A=np.concatenate([q.reshape(48,-1).real for q in d.values()]+[q.reshape(48,-1).imag for q in d.values()],1).astype(float);accumulate(f,A)
 A=[]
 for m in sorted(set(names['Xb'])|set(names['Xc'])):
  x,y=names['Xb'].get(m),names['Xc'].get(m);a=x if x is not None else y;w=np.concatenate([x if x is not None else np.zeros_like(a),y if y is not None else np.zeros_like(a)],0).reshape(96,-1);A.extend((w.real,w.imag))
 A=np.concatenate(A,1).astype(float);accumulate('mixed',A);out.append(rec);print(rec,flush=True)
# Combined Gram is diagnostic only; at extreme condition it loses small eigenvalues.
res={'records':out,'aggregate_gram_eigs':{f:[float(np.linalg.eigvalsh(A)[0]),float(np.linalg.eigvalsh(A)[-1])]for f,A in G.items()},'status':'unweighted polynomial coefficient conditioning diagnostics; not physical norms or rigorous error bounds'}
Path('/tmp/ab2/condition.json').write_text(json.dumps(res,indent=2))
