"""One actual velocity, v0 and v1 passive vector histories (no influence on u).
The v1 initialization at the first stored record crossing is a diagnostic only.
"""
import os,sys,ctypes as ct,subprocess,json,time,hashlib,argparse
from pathlib import Path
for x in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[x]='1'
import numpy as np
R=Path(os.environ['DRNAS_REPO']);H=R/'runtime/core/integration/fluid3d/handover';sys.path.insert(0,str(H));sys.path.insert(0,str(R/'runtime/core/integration'))
from evolve import dns,initial,write,sha,WORST,need
from pressure import zones
from particles import gather

def library(folder):
 src=Path(__file__).with_name('passive.cpp');dst=folder/('passive_'+sha(src)+'.so')
 if not dst.exists():subprocess.run(['g++','-std=c++17','-O3','-march=native','-fopenmp','-fno-math-errno','-fPIC','-shared','-I'+str(H),str(src),'-l:libfftw3.so.3','-o',str(dst)],check=True)
 lib=ct.CDLL(str(dst.absolute()));I,D,P=ct.c_int,ct.c_double,ct.c_void_p;lib.create_grid.argtypes=[I,D,D,I];lib.create_grid.restype=P;lib.passive_advance.argtypes=[P,P,P,I,D,D,D,P,I];lib.drop_grid.argtypes=[P];lib.drop_grid.restype=None;return lib

def matrix(mu,a,b):return np.einsum('ap,ip,jp->aij',mu,a,b,optimize=True)
def fnorm(x):return float(np.max(np.abs(x)))
def basis(g,kap):
 # Smooth, positive C∞ low-pass multiplier exp[-(k_i/κ)²], real convolution
 # on R³ Gaussian; high-pass 1-low. Sum 8 products = 1, not orthogonal.
 lo=np.exp(-(g.k/kap)**2);hi=1-lo
 return np.stack([np.prod(np.where(((code>>np.arange(3))&1)[:,None],hi,lo),axis=0) for code in range(8)])
def diagnose(g,actual,base,xa,mu,birth_norm,birth_Z,birth_cost,ledger):
 w=g.curl(actual);v=base;F=w-v;W,V,G=g.real(np.stack([w,v,F]));M=float(np.max(np.linalg.norm(W,axis=0))+birth_norm);z=lambda f:float(np.sum(g.weight*np.sum(abs(f)**2,axis=0))/2);L1=float(np.mean(np.linalg.norm(G,axis=0)));cross=float(np.sum(g.weight*np.sum((v.conj()*F).real,axis=0)));part=[z(v),z(F),cross]
 # Positive Lagrangian quadrature at same fixed-ID particles, C,N,O_cube only.
 interp=gather(g,xa,6);wp=np.array([interp(d) for d in W]);vp=np.array([interp(d) for d in V]);fp=wp-vp
 J=matrix(mu,wp,wp)/2;Jv=matrix(mu,vp,vp)/2;Jf=matrix(mu,fp,fp)/2;Jx=(matrix(mu,vp,fp)+matrix(mu,fp,vp))/2
 zone_price=2*np.linalg.svd(J-Jv,compute_uv=False).sum()/M if M else 0
 Jglobal=np.einsum('ip,jp->ij',W.reshape(3,-1),W.reshape(3,-1))/2/g.size;Vglobal=np.einsum('ip,jp->ij',V.reshape(3,-1),V.reshape(3,-1))/2/g.size
 # Full smooth sector Gram on particles; global Gram price computed separately through Parseval.
 sectors=[]
 for kap in (4,8):
  ww=[];vv=[]
  for mask in basis(g,kap):
   ww.extend(interp(d) for d in g.real(w*mask));vv.extend(interp(d) for d in g.real(v*mask))
  ww=np.array(ww);vv=np.array(vv);A=matrix(mu,ww,ww)/2;B=matrix(mu,vv,vv)/2
  delta=A-B;price=2*np.linalg.svd(delta,compute_uv=False).sum()/(27*np.sqrt(125)*M) if M else 0 # B1=27, B2=sqrt(125), Gaussian TV<=1, complement<=2
  sectors.append(dict(kap=kap,Gram=A.tolist(),passive_Gram=B.tolist(),price=float(price),closure=float(fnorm(A.reshape(3,8,3,8,3).sum((1,3))-J))))
 return dict(Z=z(w),Z_passive=z(v),Z_fresh=z(F),cross=cross,closure=abs(z(w)-sum(part)),actual_L1=L1,M=M,birth_Z=birth_Z,energy_bound=np.sqrt(2)*float(ledger[0]-birth_cost),passive_ratio=z(v)/birth_Z,local_actual=J.tolist(),local_passive=Jv.tolist(),local_fresh=Jf.tolist(),local_cross=Jx.tolist(),local_closure=fnorm(J-Jv-Jf-Jx),zone_price=float(zone_price),global_price=float(2*np.linalg.svd(Jglobal-Vglobal,compute_uv=False).sum()/M if M else 0),sectors=sectors)

def run(folder,N,dt,cfl,sample,threads):
 folder.mkdir(exist_ok=True,parents=True);lib=library(folder.parent);g=dns.Mesh([N]*3,[1.]*3);ic=WORST/'ic/opt09.npz';a,meta=dns.load_ic(ic,g);u,x=initial(g,a,np.array(meta['marker']),12);u=np.vstack([u,g.curl(a),np.zeros_like(a)]);ledger=np.zeros(3);grid=lib.create_grid(N,1.,1e-4,threads);x0=x.copy();lab=zones(np.prod(np.cos((x0[1:]-x0[0])/2)**8,axis=1))[0];mu=lab*(2.4**3/np.prod(g.period))/len(x0[1:]);Z0=dns.moments(g,a)[1];norm0=float(np.max(np.linalg.norm(g.real(g.curl(a)),axis=0)));born=None;rows=[];begin=time.time();end=round(.5/sample)
 spec=dict(N=N,dt=dt,cfl=cfl,sample=sample,threads=threads,ic=sha(ic),native=sha(H/'advance.cpp'),passive=sha(Path(__file__).with_name('passive.cpp')),Z0=Z0)
 try:
  for i in range(end+1):
   if i:
    count=6 if born is not None else 3
    steps=lib.passive_advance(grid,u.ctypes.data,x.ctypes.data,len(x),sample,dt,cfl,ledger.ctypes.data,count);need(steps>=0,'native step failure')
   else:steps=0
   E,Z=dns.moments(g,u[:3]);tail=float(np.sum(g.q*g.weight*np.sum(abs(u[:3])**2,axis=0)*g.edge)/(2*Z));
   if born is None and Z>=2*Z0:
    u[7:10]=g.curl(u[:3]);born=(i,Z,float(np.max(np.linalg.norm(g.real(u[7:10]),axis=0))),float(ledger[0]));
   d0=diagnose(g,u[:3],u[4:7],x[1:],mu,norm0,Z0,0.,ledger)
   d1=diagnose(g,u[:3],u[7:10],x[1:],mu,born[2],born[1],born[3],ledger) if born else None
   row=dict(t=i*sample,steps=steps,E=E,Z=Z,tail=tail,ledger=ledger.tolist(),old=d0,recent=d1);rows.append(row);write(folder/'results.json',dict(spec=spec,born=born,rows=rows));print(N,i,row['t'],Z/Z0,d0['Z_passive'],d0['Z_fresh'],d0['cross'],time.time()-begin,flush=True)
 finally:lib.drop_grid(grid)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('folder',type=Path);p.add_argument('--N',type=int,required=True);p.add_argument('--dt',type=float,default=.01);p.add_argument('--cfl',type=float,default=.55);p.add_argument('--sample',type=float,default=.025);p.add_argument('--threads',type=int,default=3);run(**vars(p.parse_args()))
