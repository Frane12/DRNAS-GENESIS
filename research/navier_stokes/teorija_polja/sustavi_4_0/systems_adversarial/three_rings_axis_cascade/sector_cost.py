"""Hellinger/normalized-amplitude diagnostic of energy distribution.
The material-vorticity path cost in DRNAS_Cijena_preuzimanja is distinct.
Use disjoint Fourier projectors and positive modal covariance diagonals."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.integrate import simpson
def calc(M,R):
 # M=sector energy array, R=4 signed energy rates, each with matching shape.
 E=M.sum();p=M/E;total_rates=R.reshape(4,-1).sum(1)
 dp=(R-total_rates.reshape((4,)+(1,)*M.ndim)*p)/E;dt=dp.sum(0)
 inv=np.divide(1.,4*p,out=np.zeros_like(p),where=p>0)
 K=float(np.sum(inv*dt**2));parts=np.sum((inv*dt)*dp,axis=tuple(range(1,1+M.ndim)))
 return p,K,parts
def run(files,out):
 result={}
 for f in files:
  d=json.load(open(f));rows=[]
  for a in d['rows']:
   M=np.array(a['sector_E']);R=np.array(a['sector_rates']);z=[]
   for j,kap in enumerate(d['thresholds']):
    # trace=scalar energy per sector, diagonal=orthogonal velocity component energies.
    p,ks,src=calc(np.trace(M[j],axis1=-2,axis2=-1),np.trace(R[:,j],axis1=-2,axis2=-1))
    v,kvec,srcvec=calc(np.diagonal(M[j],axis1=-2,axis2=-1),np.diagonal(R[:,j],axis1=-2,axis2=-1))
    z.append(dict(threshold=kap,p=p.tolist(),component_p=v.tolist(),K_sector=ks,K_sector_component=kvec,K_sector_sources=src.tolist(),K_component_sources=srcvec.tolist(),coarsening_gap=kvec-ks))
   rows.append(dict(t=a['t'],E=a['E'],Z=a['Z'],costs=z))
  summaries=[]
  for j,kap in enumerate(d['thresholds']):
   t=np.array([r['t'] for r in rows]);ks=np.array([r['costs'][j]['K_sector'] for r in rows]);kv=np.array([r['costs'][j]['K_sector_component'] for r in rows])
   p0,p1=[np.array(rows[k]['costs'][j]['p']) for k in (0,-1)];v0,v1=[np.array(rows[k]['costs'][j]['component_p']) for k in (0,-1)]
   ang=lambda a,b:float(np.arccos(np.clip(np.sum(np.sqrt(np.maximum(a,0)*np.maximum(b,0))),-1,1)))
   Ls=simpson(np.sqrt(ks),x=t);Lv=simpson(np.sqrt(kv),x=t)
   summaries.append(dict(threshold=kap,sector_length=float(Ls),component_length=float(Lv),endpoint_sector_angle=ang(p0,p1),endpoint_component_angle=ang(v0,v1),
     max_sector_K=float(ks.max()),max_sector_t=float(t[ks.argmax()]),max_component_K=float(kv.max()),max_component_t=float(t[kv.argmax()]),
     min_coarsening_gap=float(np.min(kv-ks)),
     max_source_sum_error=float(max(abs(sum(r['costs'][j]['K_component_sources'])-r['costs'][j]['K_sector_component']) for r in rows))))
  result[Path(f).name]=dict(N=d['N'],T=d['T'],rows=rows,summaries=summaries)
 Path(out).write_text(json.dumps(result,separators=(',',':'),allow_nan=False))
 for f,x in result.items():
  print(f)
  for s in x['summaries']:print(s)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('files',nargs='+');p.add_argument('--out',required=True);run(**vars(p.parse_args()))
