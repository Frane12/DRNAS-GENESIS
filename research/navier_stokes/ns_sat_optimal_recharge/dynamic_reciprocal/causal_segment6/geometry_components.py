import numpy as np, scipy.fft as fft, zipfile,json,sys,gc,argparse
from pathlib import Path

def ks(n):
 k=fft.fftfreq(n,1/n); kr=fft.rfftfreq(n,1/n);return [kr[None,None,:],k[None,:,None],k[:,None,None]]
def cross(a,b):return np.stack([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
def dot(a,b):return np.einsum('ixyz,ixyz->xyz',a,b)
def quad(x,S,y):return np.einsum('ixyz,ijxyz,jxyz->xyz',x,S,y)
def proj(U,k,q):
 d=sum(x*y for x,y in zip(U,k));den=q.copy();den[0,0,0]=1;return [x-y*d/den for x,y in zip(U,k)]
def eng(U,V,n,fac=1):
 w=np.ones(n//2+1);w[1:-1]=2;return float(sum(np.sum(w[None,None,:]*fac*(x.conj()*y).real,dtype='d') for x,y in zip(U,V)))
def source(path,N):
 if path.endswith('.npz'):
  a=np.load(path);N=int(a['n']);return N,[v.transpose(2,1,0)[:,:,:N//2+1] for v in a['u']],False
 if path.endswith('.zip'):
  z=zipfile.ZipFile(path);meta=json.loads(z.read('state.json'));N=meta['N'];raw=z.read('state.f32');u=np.frombuffer(raw,'<f4').reshape(4,N,N,N)[:3]
 else:u=np.memmap(path,dtype='<f4',mode='r',shape=(4,N,N,N))[:3]
 K=ks(N);h=2*np.pi/N;U=[fft.rfftn(u[i].astype('d'),norm='forward',workers=2)*np.exp(-.5j*h*K[i]) for i in range(3)]
 for x in U:x[:,:,N//2]=0;x[:,N//2,:]=0;x[N//2,:,:]=0
 return N,U,True

def evaluate(path,N,nu,cut,n,eps,delta,pressure_source_audit=False):
 assert n>6*cut;srcN,U,mac=source(path,N);K=ks(srcN);q=sum(x*x for x in K);V=proj(U,K,q);fullD=nu*eng(V,V,srcN,q*q);fullZ=eng(V,V,srcN,q);del U;gc.collect()
 k=ks(n);q=sum(x*x for x in k);mask=q<=cut*cut;idx=fft.fftfreq(n,1/n).astype(int)%srcN
 U=[x[np.ix_(idx,idx,np.minimum(np.arange(n//2+1),srcN//2))]*mask for x in V];del V;gc.collect();iv=lambda x:fft.irfftn(x,s=(n,n,n),norm='forward',workers=2);fw=lambda x:fft.rfftn(x,norm='forward',workers=2)
 v=np.stack([iv(x) for x in U]);A=np.stack([np.stack([iv(1j*k[j]*U[i]) for j in range(3)]) for i in range(3)]);S=.5*(A+A.swapaxes(0,1));om=np.stack([A[2,1]-A[1,2],A[0,2]-A[2,0],A[1,0]-A[0,1]])
 g=dot(om,om);r=np.sqrt(np.maximum(g,eps));xi=om/r;alpha=quad(xi,S,xi);Sxi=np.einsum('ijxyz,jxyz->ixyz',S,xi);s=Sxi-alpha*xi;ss=dot(s,s);S2=np.einsum('ijxyz,ijxyz->xyz',S,S);T2=S2-1.5*alpha**2-2*ss
 # pressure fully derived from u, and its material derivative from full w (no independently prescribed pressure)
 Q=np.einsum('ijxyz,jixyz->xyz',A,A);den=q.copy();den[0,0,0]=1;ph=fw(Q)/den;ph[0,0,0]=0
 HP=np.stack([np.stack([iv(-k[i]*k[j]*ph) for j in range(3)]) for i in range(3)]);trHP=sum(HP[i,i] for i in range(3));P0=HP.copy()
 for i in range(3):P0[i,i]-=trHP/3
 pp=quad(xi,P0,xi);ps=dot(s,np.einsum('ijxyz,jxyz->ixyz',P0,xi));pnorm=np.sqrt(np.einsum('ijxyz,ijxyz->xyz',P0,P0)+delta**2)
 bh=proj([fw(x) for x in cross(v,om)],k,q);a=[q*x for x in U];w=[b-nu*x for b,x in zip(bh,a)];H=eng(a,w,n);Z=eng(U,U,n,q);D=nu*eng(a,a,n);E=.5*eng(U,U,n)
 Qt=np.zeros_like(g)
 for i in range(3):
  for j in range(3):Qt+=2*A[i,j]*iv(1j*k[i]*w[j])
 pth=fw(Qt)/den;pth[0,0,0]=0
 pressure_qnorm2=float(np.mean((Q-np.mean(Q))**2));pressure_qhalf_dot=float(2/3*np.mean((Q-np.mean(Q))*(Qt-np.mean(Qt))))
 pressure_gradient_norm2=2/3*eng([fw(Q)],[fw(Q)],n,q)
 pressure_sources=None
 if pressure_source_audit:
  q0=Q-np.mean(Q)
  trA3=np.einsum('ijxyz,jkxyz,kixyz->xyz',A,A,A)
  nlcubic=-4/3*float(np.mean(q0*trA3,dtype='d'));del trA3
  nlpress=-4/3*float(np.mean(q0*np.einsum('ijxyz,ijxyz->xyz',S,HP),dtype='d'))
  mixed=0.;pressure_grad=0.
  for l in range(3):
   DA=np.stack([np.stack([iv(-k[l]*k[j]*U[i]) for j in range(3)]) for i in range(3)])
   mixed+=float(np.mean(q0*np.einsum('ijxyz,jixyz->xyz',DA,DA),dtype='d'))
   pressure_grad+=float(np.mean(iv(1j*k[l]*ph)*np.einsum('ijxyz,ijxyz->xyz',DA,HP),dtype='d'));del DA
  mixed*=(-4/3*nu)
  diff=-nu*pressure_gradient_norm2
  pressure_tensor=float(np.mean(np.einsum('ijxyz,ikxyz,jkxyz->xyz',S,HP,HP),dtype='d'))
  pressure_sources=dict(cubic=nlcubic,pressure_strain=nlpress,pressure_strain_gradient=-4/3*pressure_grad,pressure_strain_tensor=4/3*pressure_tensor,pressure_strain_split_residual=nlpress-(-4/3*pressure_grad+4/3*pressure_tensor),mixed_viscosity=mixed,pressure_gradient_diffusion=diff,signed_sum=nlcubic+nlpress+mixed+diff,residual=pressure_qhalf_dot-(nlcubic+nlpress+mixed+diff))
  assert abs(pressure_sources['residual'])<1e-8*max(1,abs(pressure_qhalf_dot),abs(nlcubic),abs(nlpress))
  assert abs(pressure_sources['pressure_strain_split_residual'])<1e-8*max(1,abs(nlpress),abs(pressure_grad),abs(pressure_tensor))
  del q0

 # D_t pressure Hessian, accumulate contractions and trace; no full D_t matrix needed
 traceDP=np.zeros_like(g); dp_xi=np.zeros_like(g);dp_norm=np.zeros_like(g)
 for i in range(3):
  for j in range(3):
   d=iv(-k[i]*k[j]*pth)
   for l in range(3):d+=v[l]*iv(-1j*k[i]*k[j]*k[l]*ph)
   dp_xi+=xi[i]*xi[j]*d;dp_norm+=P0[i,j]*d
   if i==j:traceDP+=d
 pressure_material_half_dot=float(np.mean(dp_norm,dtype='d'));pressure_Knorm2=float(np.mean(pnorm**2-delta**2,dtype='d'))
 dp_xi-=traceDP/3;dp_norm/=pnorm
 del Qt,pth,A;gc.collect()
 # viscous material terms in orientation and strain
 lapom=np.stack([iv(-q*fw(x)) for x in om]);C=nu*(lapom-xi*dot(xi,lapom))/r;gnu=2*nu*dot(om,lapom);Vxi=np.zeros_like(om)
 for i in range(3):
  for j in range(3):Vxi[i]+=iv(-.5j*nu*q*(k[j]*U[i]+k[i]*U[j]))*xi[j]
 Va=dot(xi,Vxi)+2*dot(s,C);svis=dot(s,Vxi+np.einsum('ijxyz,jxyz->ixyz',S,C)-alpha*C);vis=alpha*Va+(5/6)*svis+gnu/12
 # independent direct material equations in physical tensor form, not the reduced reserve formula
 DSxi=-np.einsum('ijxyz,jxyz->ixyz',S,Sxi)-np.einsum('ijxyz,jxyz->ixyz',HP,xi)+Vxi # Ω² ξ=0
 xdot=s+C;adot=dot(xi,DSxi)+2*dot(xdot,Sxi);sdot=DSxi+np.einsum('ijxyz,jxyz->ixyz',S,xdot)-adot*xi-alpha*xdot;gdot=2*alpha*g+gnu
 r0=.5*alpha**2+5/12*ss+g/12;r1=r0+5/12*(pp+pnorm)
 pressure_rot=dot(xdot,np.einsum('ijxyz,jxyz->ixyz',P0,xi));r0dot=alpha*adot+5/6*dot(s,sdot)+gdot/12;r1dot=r0dot+5/12*(dp_xi+2*pressure_rot+dp_norm)
 cubic=-.5*alpha**3;plane=alpha*T2/3;ax=-alpha*pp;p_transport=5/12*(dp_xi+dp_norm);vis_p=5/6*dot(C,np.einsum('ijxyz,jxyz->ixyz',P0,xi));reduced=cubic+plane+ax+p_transport+vis+vis_p
 x=np.clip((g-eps)/eps,0,1);chi=x*x*(3-2*x);chip=np.where((g>eps)&(g<2*eps),6*x*(1-x)/eps,0);mean=lambda a:float(np.mean(a,dtype='d'));raw=mean(chi*r1);cutoff=mean(chip*gdot*r1);Rdot=mean(chi*r1dot)+cutoff;normStock=raw/Z**2;normdot=Rdot/Z**2-4*H*normStock/Z
 # Independently audit four nonnegative component stocks and their directed exchanges.
 rA=.5*alpha**2;rS=5/12*ss;rG=g/12;rP=5/12*(pp+pnorm)
 # derivatives include moving vorticity-direction terms, actual material pressure and individual cutoff terms
 dA=alpha*adot;dS=5/6*dot(s,sdot);dG=gdot/12;dP=5/12*(dp_xi+2*pressure_rot+dp_norm)
 stocks={name:mean(chi*r) for name,r in [('axial',rA),('transverse',rS),('vorticity',rG),('pressure',rP)]}
 derivatives={name:mean(chi*d+chip*gdot*r) for name,d,r in [('axial',dA,rA),('transverse',dS,rS),('vorticity',dG,rG),('pressure',dP,rP)]}
 cuts={name:mean(chip*gdot*r) for name,r in [('axial',rA),('transverse',rS),('vorticity',rG),('pressure',rP)]}
 exchange_AS=5/3*mean(chi*alpha*ss);exchange_AG=mean(chi*alpha*g/6);exchange_SP=5/6*mean(chi*ps)
 component_sources={
 'axial':dict(cubic=mean(chi*cubic),plane=mean(chi*plane),axial_pressure=mean(chi*ax),from_transverse=exchange_AS,to_vorticity=-exchange_AG,viscosity=mean(chi*alpha*Va),cutoff=cuts['axial']),
 'transverse':dict(to_axial=-exchange_AS,to_pressure=-exchange_SP,viscosity=5/6*mean(chi*svis),cutoff=cuts['transverse']),
 'vorticity':dict(from_axial=exchange_AG,viscosity=mean(chi*gnu/12),cutoff=cuts['vorticity']),
 'pressure':dict(material_pressure=mean(chi*p_transport),from_transverse=exchange_SP,visc_pressure_orientation=mean(chi*vis_p),cutoff=cuts['pressure'])}
 pressure_split=dict(parallel_stock=mean(chi*5/12*pp),norm_stock=mean(chi*5/12*pnorm),parallel_material=mean(chi*5/12*dp_xi),norm_material=mean(chi*5/12*dp_norm),orientation=5/6*mean(chi*pressure_rot),parallel_cutoff=mean(chip*gdot*pp*5/12),norm_cutoff=mean(chip*gdot*pnorm*5/12))
 component_residuals={k:derivatives[k]-sum(component_sources[k].values()) for k in derivatives}
 assert max(abs(x) for x in component_residuals.values())<1e-8*max(1.,abs(Rdot))
 out=dict(path=str(path),sourceN=srcN,grid=n,cut=cut,eps=eps,delta=delta,nu=nu,E=E,Z_full=Z,H=H,D=D,Dretained=D/fullD,Zretained=Z/fullZ,positive_stock=raw,stock_min=float(np.min(r1[g>eps])),Rdot=Rdot,normalized_stock=normStock,normalized_Rdot=normdot,Jprime=max(H,0)**2/Z**3,raw_terms={name:mean(chi*x) for name,x in [('axial_cubic',cubic),('plane_strain',plane),('axial_anisotropic_pressure',ax),('material_pressure',p_transport),('viscosity',vis),('visc_pressure_orientation',vis_p)]},pressure_l2=dict(qnorm2=pressure_qnorm2,Knorm2=pressure_Knorm2,norm_identity_residual=pressure_Knorm2-2/3*pressure_qnorm2,material_half_dot=pressure_material_half_dot,direct_half_dot=pressure_qhalf_dot,transport_commutator_residual=pressure_material_half_dot-pressure_qhalf_dot,gradient_norm2=pressure_gradient_norm2),pressure_source_audit=pressure_sources,pressure_split=pressure_split,component_stocks=stocks,component_derivatives=derivatives,component_sources=component_sources,component_residuals=component_residuals,component_sum_residual=sum(derivatives.values())-Rdot,cutoff= cutoff,exact_local_residual_weighted_max=float(np.max(abs((r1dot-reduced)*chi))),joint_integral_residual=float(Rdot-(mean(chi*reduced)+cutoff)),pressure_t_source_mean=mean(traceDP),active_fraction=mean(chi));return out
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('path');p.add_argument('--N',type=int,default=192);p.add_argument('--nu',type=float,default=.001);p.add_argument('--cut',type=int,default=20);p.add_argument('--grid',type=int,default=128);p.add_argument('--eps',type=float,default=1e-4);p.add_argument('--delta',type=float,default=1e-4);p.add_argument('--pressure-source-audit',action='store_true');a=p.parse_args();print(json.dumps(evaluate(a.path,a.N,a.nu,a.cut,a.grid,a.eps,a.delta,a.pressure_source_audit),indent=2))
