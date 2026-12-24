import numpy as np, scipy.fft as fft, zipfile,glob,sys,json,gc
from pathlib import Path
srcN=256; h=2*np.pi/srcN; nu=.001
z=zipfile.ZipFile(next(Path(sys.argv[1]).glob('*.zip')))
raw=z.read('state.f32')
u=np.frombuffer(raw,'<f4').reshape(4,srcN,srcN,srcN)[:3]
def ks(n):
 k=fft.fftfreq(n,1/n); kr=fft.rfftfreq(n,1/n)
 return [kr[None,None,:],k[None,:,None],k[:,None,None]]
def wt(n):
 w=np.ones(n//2+1);w[1:-1]=2
 return w[None,None,:]
def eng(a,b,n,fac=1):return float(sum(np.sum(wt(n)*fac*(x.conj()*y).real,dtype='d') for x,y in zip(a,b)))
def proj(a,k,q):
 den=q.copy();den[0,0,0]=1
 d=sum(x*y for x,y in zip(a,k))
 return [x-y*d/den for x,y in zip(a,k)]
K=ks(srcN);q=sum(x*x for x in K)
U=[fft.rfftn(u[i].astype('d'),norm='forward',workers=2)*np.exp(-.5j*h*K[i]) for i in range(3)]
del raw,u; gc.collect()
# Nyquist components lack unambiguous half-cell phase; remove all Nyquist planes in every component and report loss.
Un=[x.copy() for x in U]
for x in U:
 x[:,:,srcN//2]=0;x[:,srcN//2,:]=0;x[srcN//2,:,:]=0
full_before={'E':.5*eng(Un,Un,srcN),'Z_mobile':.5*eng(Un,Un,srcN,q),'D':nu*eng(Un,Un,srcN,q*q)}
full_nyq_removed={'E':.5*eng(U,U,srcN),'Z_mobile':.5*eng(U,U,srcN,q),'D':nu*eng(U,U,srcN,q*q),'div_rms':np.sqrt(eng([sum(x*y for x,y in zip(U,K))],[sum(x*y for x,y in zip(U,K))],srcN))}
V=proj(U,K,q); diff=[x-y for x,y in zip(U,V)]
full_projected={'E':.5*eng(V,V,srcN),'Z_mobile':.5*eng(V,V,srcN,q),'D':nu*eng(V,V,srcN,q*q),'projection_L2_rel':np.sqrt(eng(diff,diff,srcN)/eng(U,U,srcN)),'projection_H1_rel':np.sqrt(eng(diff,diff,srcN,q)/eng(U,U,srcN,q))}
del Un,U,diff;gc.collect()
n=128;cut=20; k=ks(n);q=sum(x*x for x in k); m=q<=cut*cut; gate=q<=42*42; idx=fft.fftfreq(n,1/n).astype(int)%srcN
U=[x[np.ix_(idx,idx,np.arange(n//2+1))]*m for x in V]
inv=lambda x:fft.irfftn(x,s=(n,n,n),norm='forward',workers=2)
fw=lambda x:fft.rfftn(x,norm='forward',workers=2)
def rhs(u):
 vel=[inv(x) for x in u]; adv=[sum(vel[j]*inv(1j*k[j]*u[i]) for j in range(3)) for i in range(3)]
 return [x*gate for x in proj([-fw(adv[i])-nu*q*u[i] for i in range(3)],k,q)]
def H(u,F):return eng([q*x for x in u],F,n)
# derivative through true projected quadratic RHS, bilinear polarization
F=rhs(U)
vel=[inv(x) for x in U]; vt=[inv(x) for x in F]
advprime=[sum(vt[j]*inv(1j*k[j]*U[i])+vel[j]*inv(1j*k[j]*F[i]) for j in range(3)) for i in range(3)]
Ft=[x*gate for x in proj([-fw(advprime[i])-nu*q*F[i] for i in range(3)],k,q)]
true=eng([q*x for x in F],F,n)+eng([q*x for x in U],Ft,n)
H0=H(U,F)
# exactly forward midpoint of dealiased projected Galerkin at two dt, each independent from frozen U.
out=[]
for dt in [1e-3,5e-4,2.5e-4]:
 mid=[x+.5*dt*y for x,y in zip(U,F)]
 Fmid=rhs(mid)
 nxt=[x+dt*y for x,y in zip(U,Fmid)]
 Hn=H(nxt,rhs(nxt)); slope=(Hn-H0)/dt
 out.append({'dt':dt,'H_next':Hn,'slope':slope,'abs_error':abs(slope-true)})
print(json.dumps({'N':n,'initial_cut':cut,'evolution_cut':42,'H0':H0,'Hprime_exact_Galerkin':true,'rows':out},indent=2))
