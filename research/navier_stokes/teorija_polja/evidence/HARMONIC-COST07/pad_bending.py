"""Same-state padding of the quintic bending identity (not DNS refinement)."""
import numpy as np, scipy.fft as ft, zipfile,io,json,sys
from pathlib import Path
VOL=(2*np.pi)**3

def run(path,m):
 with zipfile.ZipFile(path) as z: raw=z.read('fourier-checkpoints.npz')
 U=np.load(io.BytesIO(raw))['u_288']; n=U.shape[1]; k=ft.fftfreq(n,1/n); ks=[k[:,None,None],k[None,:,None],k[None,None,:]]; k2=sum(x*x for x in ks)
 def inv(v):
  P=np.zeros((m,m,m),complex); d=(m-n)//2; P[d:d+n,d:d+n,d:d+n]=ft.fftshift(v)
  y=ft.ifftn(ft.ifftshift(P),workers=2,overwrite_x=True).real.copy(); y*=m**3;return y
 O=[1j*(ks[1]*U[2]-ks[2]*U[1]),1j*(ks[2]*U[0]-ks[0]*U[2]),1j*(ks[0]*U[1]-ks[1]*U[0])]
 om=[inv(o) for o in O]; a2=sum(x*x for x in om); along=[]
 for i in range(3):
  q=np.zeros_like(a2)
  for j in range(3):q+=om[j]*inv(1j*ks[j]*O[i])
  along.append(q)
 dot=sum(om[i]*along[i] for i in range(3))
 rows=[]
 for K in (8,16,32):
  mask=k2>=K*K; aa=0.; ab=0.
  for i in range(3):
   w=inv(U[i]*mask); ab-=float(np.mean(w*(a2*along[i]+2*om[i]*dot)))
   del w
   for j in range(3):aa+=float(np.mean(a2*om[i]*om[j]*inv(1j*ks[j]*U[i]*mask)))
  rows.append(dict(K=K,Ah=aa*VOL,Ab=ab*VOL,rel=abs(aa-ab)/max(1/VOL,abs(aa))))
 print(n,m,rows,flush=True);return dict(n=n,pad=m,rows=rows)
if __name__=='__main__':
 out=[run(sys.argv[1],160),run(sys.argv[2],224)]
 Path(__file__).with_name('pad_results.json').write_text(json.dumps(out,indent=2)+'\n')
