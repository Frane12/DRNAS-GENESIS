"""Local temporal refinement from an existing real saved checkpoint, no reset of particles."""
import os,sys,ctypes as ct,json,time
from pathlib import Path
R=Path(os.environ['DRNAS_REPO']);sys.path.insert(0,str(R/'runtime/core/integration/fluid3d/handover'));sys.path.insert(0,str(R/'runtime/core/integration'))
from evolve import dns,library,write,sha,need,np
folder=Path('N80half');book=json.load(open(folder/'run.json'));a=next(v for v in book['rows'] if abs(v['t']-.225)<1e-10);p=folder/a['path'];need(sha(p)==a['sha256'],'source mismatch');
with np.load(p) as d:u=d['u'];x=d['x'];ledger=d['ledger']
out=Path('N80dense');out.mkdir(exist_ok=True);g=dns.Mesh([80]*3,[1.]*3);lib=library(out.parent);grid=lib.create_grid(80,1.,1e-4,3);rows=[];begin=time.time();dt=.00125;sample=.0025;cfl=.1375;sp=dict(book['spec'],dt=dt,sample=sample,cfl=cfl,anchor_sha=a['sha256'],anchor_t=a['t'])
try:
 for i in range(41):
  steps=lib.advance(grid,u.ctypes.data,x.ctypes.data,len(x),sample,dt,cfl,ledger.ctypes.data) if i else 0;need(steps>=0,'step');path=out/f'{i:03}.npz';np.savez(path,u=u,x=x,ledger=ledger);E,Z=dns.moments(g,u[:3]);edge=float(np.sum(g.q*g.weight*np.sum(abs(u[:3])**2,axis=0)*g.edge)/(2*Z));rows.append(dict(t=a['t']+sample*i,steps=steps,E=E,Z=Z,tail=edge,ledger=ledger.tolist(),marker=x[0].tolist(),path=path.name,sha256=sha(path)));write(out/'run.json',dict(spec=sp,rows=rows));print(i,rows[-1]['t'],Z,time.time()-begin,flush=True)
finally:lib.drop_grid(grid)
