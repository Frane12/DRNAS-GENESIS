import numpy as np, scipy.fft as fft, zipfile, io, json, hashlib, sys
from pathlib import Path
Z=Path(sys.argv[1]);out=Path(sys.argv[2]);L=16.;nu=.02

def audit(U):
 n=U.shape[1];m=(n-1)//3;kx=2*np.pi*fft.fftfreq(n,L/n);kz=2*np.pi*fft.rfftfreq(n,L/n);k=np.broadcast_arrays(kx[:,None,None],kx[None,:,None],kz[None,None,:]);k2=sum(x*x for x in k);wt=np.ones(n//2+1)*2;wt[0]=wt[-1]=1;wt=wt[None,None,:];vol=L**3
 mask=[k2<4,(k2>=4)&(k2<16),k2>=16]
 def I(x):return fft.irfftn(x,s=(n,n,n),axes=(-3,-2,-1),workers=3)*n**3
 def F(x):return fft.rfftn(x,axes=(-3,-2,-1),workers=3)/n**3
 def ip(a,b):return float(vol*np.mean(np.sum(a*b,axis=0)))
 def cross(a,b):return np.stack([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
 un=[I(U*h) for h in mask];u=sum(un);energy=.5*np.sum(abs(U)**2,axis=0)*wt*vol
 omega=I(1j*cross(k,U));N=F(cross(u,omega)); transfer=np.sum((U.conj()*N).real,axis=0)*wt*vol
 E=np.array([energy[h].sum() for h in mask]);Z=np.array([(k2*energy)[h].sum() for h in mask]);M4=np.array([(k2*k2*energy)[h].sum() for h in mask]);TE=np.array([transfer[h].sum() for h in mask]);TZ=np.array([(k2*transfer)[h].sum() for h in mask]);LH=I(k2*U*mask[2]);A=np.zeros((3,3));B=np.zeros(3);C=np.zeros(3);gradH=[]
 for j in range(3):
  adv=np.zeros_like(u)
  for d in range(3):
   deriv=I(1j*k[d]*U*mask[j]);adv+=u[d]*deriv
   if j==2:
    gradH.append(deriv)
    for a in range(3): C[a]-=ip(LH,un[a][d]*deriv)
  for i in range(3): A[i,j]=-ip(un[i],adv)
  B[j]=-ip(LH,adv)
 hh=0.;P=0.
 for d in range(3):
  du=I(1j*k[d]*U)
  for j in range(3): hh-=ip(gradH[d],du[j]*gradH[j])
  P+=ip(omega,omega[d]*du)
 cen=Z[2]/E[2];v=M4[2]/E[2]-cen**2;drive=(TZ[2]-cen*TE[2])/E[2];loss=-2*nu*v
 return dict(n=n, E=E.tolist(), Z=Z.tolist(), M4=M4.tolist(), TE=TE.tolist(), TZ=TZ.tolist(), Eprime=(TE-2*nu*Z).tolist(), Zprime=(TZ-2*nu*M4).tolist(), m=cen, variance=v, drive=drive, loss=loss, mprime=drive+loss, TEpairs=A.tolist(), TZ_H_donors=B.tolist(), TZ_HH_advectors=C.tolist(), TZ_HH_ibp=hh, global_P=P, defects=dict(energy=float(abs(TE-A.sum(axis=1)).max()),weighted=float(abs(TZ[2]-B.sum())),HH=float(abs(B[2]-hh)),HH_split=float(abs(B[2]-C.sum())),global_P=float(abs(TZ.sum()-P)),skew=float(abs(A+A.T).max()),div=float(abs(sum(k[i]*U[i] for i in range(3))).max())),outside=float(abs(U[:,np.maximum.reduce([abs(x) for x in k])>2*np.pi/L*(m+.5)]).max()))
with zipfile.ZipFile(Z) as z:
 manifest={line.split()[1].lstrip('*'):line.split()[0] for line in z.read('SHA256SUMS').decode().splitlines() if line.strip()};rows=json.loads(out.read_text()) if out.exists() else []
 names=sorted(v for v in z.namelist() if v.endswith('.npy'));already={r['name'] for r in rows}
 for name in [v for v in names if v not in already][:int(sys.argv[3])]:
  raw=z.read(name);h=hashlib.sha256(raw).hexdigest();assert h==manifest[name];U=np.load(io.BytesIO(raw));del raw
  r=audit(U);r.update(name=name,t=float(name.split('_t')[-1][:-4]),sha256=h);rows.append(r);out.write_text(json.dumps(rows,indent=2));print(name, 'm',r['m'],'mprime',r['mprime'],'TE',r['TE'][2],'TZ',r['TZ'][2],'HH',r['TZ_HH_ibp'], 'def',max(r['defects'].values()),flush=True)
