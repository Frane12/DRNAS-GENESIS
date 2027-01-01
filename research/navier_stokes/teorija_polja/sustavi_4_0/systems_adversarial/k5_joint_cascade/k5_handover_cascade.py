"""Read-only joint cascade audit on original hash-verified CORE handover snapshots.
Run from repo or set DRNAS_REPO. Never advances/resets the velocity.
"""
import os,sys,json,hashlib,argparse,time
from pathlib import Path
for x in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'): os.environ[x]='1'
import numpy as np
R=Path(os.environ.get('DRNAS_REPO',Path(__file__).resolve().parents[5] if len(Path(__file__).resolve().parents)>5 else '.'))
sys.path.insert(0,str(R/'runtime/core/integration/fluid3d/handover'))
sys.path.insert(0,str(R/'runtime/core/integration'))
from fluid3d.simultaneous.flow import Mesh,Stage,sym,mv
from particles import gather
from pressure import zones
from scipy.integrate import simpson

def sz(a):return float(np.max(np.abs(a)))
def mat(mu,a,b):return np.moveaxis(sym(np.einsum('ap,ip,jp->ija',mu,a,b,optimize=True)),2,0)
def tensor(g,a,b,mask):return np.moveaxis(sym(a.real[:,None]*b.real+a.imag[:,None]*b.imag)@(mask*g.weight).T,-1,0)
def lookup(g,p,order=6):
 interp=gather(g,p,order)
 return lambda v: np.array([interp(x) for x in v.reshape(-1,*g.shape)]).reshape((*v.shape[:-3],len(p)))
def run(folder,out,indices=None):
 book=json.loads((folder/'run.json').read_text());spec=book['spec'];g=Mesh([spec['N']]*3,spec['lens']);nu=spec['nu'];x0=np.load(folder/book['rows'][0]['path'])['x'];lab=zones(np.prod(np.cos((x0[1:]-x0[0])/2)**8,axis=1))[0];mu=lab*(2.4**3/np.prod(g.period))/len(x0[1:]);rows=[];begin=time.time()
 for i,r in enumerate(book['rows']):
  if indices is not None and i not in indices:continue
  path=folder/r['path'];data=path.read_bytes();assert hashlib.sha256(data).hexdigest()==r['sha256'];del data
  with np.load(path) as d:a=d['u'][:3];x=d['x'][1:];
  s=Stage(g,a,nu);w=s.w;interp=lookup(g,x);wp=interp(s.omega);up=interp(s.u);M=mat(mu,wp,wp)/2
  st=mv(sym(interp(s.A)),wp);vis=interp(g.real(-nu*g.q*w));wt=g.curl(s.R);D=interp(g.real(wt))+mv(interp(g.gradient(w)),up);res=D-st-vis
  m=(wp*wp).sum(0);alpha=(wp*D).sum(0)/np.maximum(m,1e-30);amp=mat(mu,wp,wp*alpha);turn=mat(mu,wp,D-wp*alpha)
  adv=s.adv;pr=-1j*g.k*s.pressure;visu=-nu*g.q*a;resu=s.N-adv-pr
  # Global kinetic energy and enstrophy use fixed orthogonal sectors. Full pressure in the velocity RHS.
  sect=[]
  for kap in (4,8,12):
   code=np.sum((np.abs(g.k)>=kap)*np.array([1,2,4])[:,None],axis=0);mask=(code[None,:]==np.arange(8)[:,None]);E=tensor(g,a,a,mask)/2;Z=tensor(g,w,w,mask)/2
   ER=np.array([tensor(g,a,f,mask) for f in (adv,pr,visu,resu)]);ZR=tensor(g,w,wt,mask)
   wl=w*mask[0];L=interp(g.real(wl));H=wp-L
   DL=interp(g.real(wt*mask[0]))+mv(interp(g.gradient(wl)),up);DH=D-DL
   local=np.array([mat(mu,L,L)/2,mat(mu,H,H)/2,mat(mu,L,H)])
   local_rate=np.array([mat(mu,L,DL),mat(mu,H,DH),mat(mu,L,DH)+mat(mu,H,DL)])
   sect.append(dict(kap=kap,E=E.tolist(),Z=Z.tolist(),ER=ER.tolist(),ZR=ZR.tolist(),local=local.tolist(),local_rate=local_rate.tolist(),local_closure=sz(local.sum(0)-M),local_rate_closure=sz(local_rate.sum(0)-mat(mu,wp,D)),global_E_rate_closure=sz(ER.sum(0)-tensor(g,a,s.R,mask))))
  row=dict(t=r['t'],snapshot=r['sha256'],Z=r['Z'],E=r['E'],tail=r['tail'],M=M.tolist(),amplitude=amp.tolist(),orientation=turn.tolist(),stretch=mat(mu,wp,st).tolist(),viscosity=mat(mu,wp,vis).tolist(),projection=mat(mu,wp,res).tolist(),sect=sect)
  rows.append(row);out.write_text(json.dumps(dict(spec=spec,rows=rows),separators=(',',':'),allow_nan=False));print(folder.name,i,r['t'],r['Z']/book['rows'][0]['Z'],time.time()-begin,flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('folder',type=Path);p.add_argument('out',type=Path);p.add_argument('--indices',type=int,nargs='+');a=p.parse_args();run(a.folder,a.out,a.indices)
