"""Simultaneous native three-axis enstrophy and full pressure balance at matched times."""
import sys,os,json,hashlib
import numpy as np
from pathlib import Path
here=Path(__file__).resolve().parent
r=next((x for x in here.parents if (x/'runtime/core/integration/fluid3d/handover/evolve.py').exists()),None)
if r is None:r=Path(os.environ['DRNAS_REPO'])
sys.path[:0]=[str(r/'runtime/core/integration'),str(r/'runtime/core/integration/fluid3d/handover')]
from evolve import dns
from pressure import padded,symbols,fft
from fluid3d.simultaneous.flow import Stage
def run(N):
 d=here/f'native{N}';book=json.loads((d/'run.json').read_text());g=dns.Mesh([N]*3,[1.,1.,1.]);gp=padded(g);nu=book['spec']['nu'];rows=[]
 for j in (20,22,23,24):
  if j>=len(book['rows']):continue
  info=book['rows'][j];p=d/info['path']
  assert hashlib.sha256(p.read_bytes()).hexdigest()==info['sha256']
  a=np.load(p)['u'][:3];s=Stage(g,a,nu)
  adv=g.project(-g.hat(np.einsum('ij...,j...->i...',g.gradient(a),g.real(a))))
  rhs_delta=float(np.sqrt(np.sum(g.weight*abs(adv-s.N)**2)/np.sum(g.weight*abs(s.N)**2)))
  w=gp.real(g.curl(a));A=gp.gradient(a)
  S=(A+A.swapaxes(0,1))/2;Sw=np.einsum('ij...,j...->i...',S,w)
  Pij=np.mean(w[:,None]*S*w[None,:],axis=(2,3,4));Zdot=np.sum(g.weight*np.real(g.curl(a).conj()*g.curl(s.R)),axis=1)
  diss=-nu*np.sum(g.weight*g.q*abs(g.curl(a))**2,axis=1)
  q=fft.rfftn(np.einsum('ij...,ji...->...',A,A));del A,S
  Hp=np.zeros((3,3))
  for i,k,t in symbols(gp):
   h=fft.irfftn(t*q,s=gp.shape);Hp[i,k]=Hp[k,i]=-np.mean(w[i]*h*w[k])
  G=np.einsum('ixyz,jxyz->ij',w,w)/2/np.prod(gp.shape)
  row=dict(t=info['t'],N=N,rhs_adv_rot_relative=rhs_delta,padded=list(gp.shape),Z=info['Z'],E=info['E'],tail=info['tail'],omega_max=float(np.max(np.linalg.norm(w,axis=0))),G=G.tolist(),P_matrix=Pij.tolist(),P_axis=Pij.sum(axis=1).tolist(),nu_axis=diss.tolist(),Zdot_axis=Zdot.tolist(),axis_closure=(Zdot-diss-Pij.sum(axis=1)).tolist(),pressure_mixed=Hp.tolist(),pressure_axis=Hp.sum(axis=1).tolist(),geom_axis=np.mean(Sw**2,axis=(1,2,3)).tolist())
  rows.append(row);(here/f'native_axis{N}.json').write_text(json.dumps(rows,indent=1));print(row['t'],row['omega_max'],row['P_axis'],row['pressure_axis'],row['axis_closure'],flush=True)
if __name__=='__main__':run(int(sys.argv[1]))
