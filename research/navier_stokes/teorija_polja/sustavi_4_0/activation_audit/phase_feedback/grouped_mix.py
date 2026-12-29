"""Frozen low/high ordered donor decomposition. Periodic Galerkin jets; no new run."""
import numpy as np,json,sys
from pathlib import Path
base=Path(__file__).resolve().parent.parent
mixdir=base/'mix_curvature' if (base/'mix_curvature').exists() else base/'mix-curvature'
sys.path.insert(0,str(mixdir))
from replay import grid,initial,fft,inv,proj,inner,NU
def run(n,stage,tau):
 k,k2,cut=grid(n);a=initial(n,k,k2,cut) if stage=='initial' else np.load(mixdir/f'N{n}_dt0.005_end.npz')['ah']*n**3
 low=k2<4; high=~low
 ul=a*low;uh=a*high
 def prep(x):return (inv(x),np.array([inv(1j*q*x) for q in k]))
 def conv(x,y):return np.einsum('i...,ij...->j...',x[0],y[1],optimize=False)
 U=[prep(ul),prep(uh)]
 group=[[(0,0)],[(0,1),(1,0)],[(1,1)]]
 def gh(g):return fft(g)*cut
 G=[gh(sum((conv(U[i],U[j]) for i,j in pairs))) for pairs in group]
 Ns=[proj(-g,k,k2) for g in G];Gsum=sum(G)
 h={'convection':-Gsum,'pressure':Gsum-proj(Gsum,k,k2),'viscosity':-NU*k2*a}
 # pressure sign QG, since -grad p=QG.
 results=[]
 for name,pairs,N in zip(['LL','LH+HL','HH'],group,Ns):
  c=k2*np.sum(np.conj(a)*N,axis=0)/n**6
  abs_c=np.abs(c);A=abs_c.sum();S=c.real.sum();Uabs=np.abs(c.real).sum()
  scale=np.sqrt(inner(k2*a,a)*max(inner(k2*q,q) for q in Ns)); mask=abs_c>tau*max(scale,1e-300)
  rows={}
  for src,H in h.items():
   V=[prep(H*low),prep(H*high)]
   dG=gh(sum((conv(V[i],U[j])+conv(U[i],V[j]) for i,j in pairs)))
   dN=proj(-dG,k,k2)
   cd=k2*np.sum(np.conj(H)*N+np.conj(a)*dN,axis=0)/n**6
   amp=np.sum(c.real[mask]*np.real(np.conj(c[mask])*cd[mask])/abs_c[mask]**2)
   rot=np.sum(cd.real[mask])-amp
   unresolved=np.sum(cd.real[~mask])
   rows[src]=dict(total=float(cd.real.sum()),amplitude=float(amp),rotation=float(rot),zero_near=float(unresolved),defect=float(cd.real.sum()-amp-rot-unresolved))
  results.append(dict(group=name,P=float(S),A=float(A),alignment=float(S/A) if A>tau*scale else None,phase_use=float(Uabs/A) if A>tau*scale else None,cancellation=float(S/Uabs) if Uabs>tau*scale else None,sources=rows))
 return dict(n=n,stage=stage,zero_relative_threshold=tau,P=sum(x['P'] for x in results),Pprime=sum(x['sources'][s]['total'] for s in h for x in results),groups=results)
if __name__=='__main__':
 n=int(sys.argv[1]);stage=sys.argv[2];tol=float(sys.argv[3]);out=run(n,stage,tol);json.dump(out,open(f'mix_{n}_{stage}_{tol}.json','w'),indent=2);print(json.dumps(out,indent=2))
