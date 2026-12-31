#!/usr/bin/env python3
"""Native full MAC archive: centered finite difference tensor contractions, not a discrete PDE identity."""
import glob,csv,zipfile,hashlib,sys,json
import numpy as np
from pathlib import Path
paths=sys.argv[1:] or [glob.glob(s)[0] for s in ['library-read-4*/*.zip','library-read-i*/*.zip']]
rows=[]
def T(a):return a.swapaxes(0,1)
def prod(a,b):return np.einsum('ik...,kj...->ij...',a,b)
def pair(a,b):return float(np.mean(np.sum(a*b,axis=(0,1))))
for file in paths:
 with zipfile.ZipFile(file) as z:
  hist={int(float(r['k'])):r for r in csv.DictReader(z.read('history.csv').decode().splitlines())}
  events=list(csv.DictReader(z.read('lab/events.csv').decode().splitlines()))
  N=int(float(hist[0]['N'])); nu=float(hist[0]['nu']); h=2*np.pi/N
  def d(f,j):return (np.roll(f,-1,axis=-1-j)-np.roll(f,1,axis=-1-j))/(2*h)
  def lap(f):return sum((np.roll(f,-1,axis=-1-j)-2*f+np.roll(f,1,axis=-1-j))/h**2 for j in range(3))
  def grad(f):return np.stack([d(f,j) for j in range(3)],axis=1)
  for m in events:
   if not m['full_file']:continue
   raw=z.read('lab/'+m['full_file']); a=np.frombuffer(raw,'<f4').reshape(4,N,N,N).astype('f8')
   u=np.stack([(a[i]+np.roll(a[i],1,axis=-1-i))/2 for i in range(3)])
   A=grad(u)
   # Diagonal velocity derivatives from face differences (as in native divergence).
   for i in range(3):A[i,i]=(a[i]-np.roll(a[i],1,axis=-1-i))/h
   S=(A+T(A))/2; Om=(A-T(A))/2
   w=np.stack([A[2,1]-A[1,2],A[0,2]-A[2,0],A[1,0]-A[0,1]])
   B=grad(w)
   C=prod(B,T(B))-prod(T(B),B)
   p=a[3]
   H=np.stack([np.stack([d(d(p,i),j) if i!=j else (np.roll(p,1,axis=-1-i)-2*p+np.roll(p,-1,axis=-1-i))/h**2 for j in range(3)]) for i in range(3)])
   J=np.stack([np.einsum('ik...,k...->i...',d(S,j),w) for j in range(3)],axis=1)
   dC=lambda b:prod(b,T(B))+prod(B,T(b))-prod(T(b),B)-prod(T(B),b)
   st=-pair(prod(S,S),C)+pair(S,dC(prod(S,B)-prod(B,S)))
   rot=-pair(prod(Om,Om),C)+pair(S,dC(-prod(B,Om)))
   pr=-pair(H,C); he=pair(S,dC(J)); vis=nu*(pair(lap(S),C)+pair(S,dC(lap(B))))
   pf=-float(np.mean(np.einsum('i...,ij...,j...->...',w,H,w)))
   key=int(float(m['k']));r=hist[key]
   record=dict(file=Path(file).name,field=m['full_file'],field_sha256=hashlib.sha256(raw).hexdigest(),k=key,t=float(m['t']),grid=N,
      G=pair(S,C),stretch=st,rotation=rot,pressure_geometry=pr,heterogeneity=he,viscosity=vis,
      pressure_vorticity_native_center_calc=pf,pressure_vorticity_saved=float(r['pressure_signed']),
      pressure_vorticity_calc_minus_saved=pf-float(r['pressure_signed']),Z_saved=float(r['enstrophy_mean']),
      Z_center_calc=float(np.mean(np.sum(w*w,axis=0))/2),Y_saved=float(r['Y']),Ydot_saved=float(r['Ydot']),
      divergence_rms=float(np.sqrt(np.mean(np.trace(A,axis1=0,axis2=1)**2))))
   rows.append(record);print(record,flush=True)
Path('physics_preturn_history/native_geometry.json').write_text(json.dumps(rows,indent=2)+'\n')
