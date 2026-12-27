import numpy as np, scipy.fft as fft, zipfile,glob,sys,json,gc
from pathlib import Path
srcN=192; h=2*np.pi/srcN; nu=.001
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
out={'full_before':full_before,'full_nyquist_removed':full_nyq_removed,'full_projected_linear':full_projected,'runs':[]}
def evaluate(n,cut):
 k=ks(n); q=sum(x*x for x in k); mask=q<=cut*cut
 indices=(fft.fftfreq(n,1/n).astype(int)%srcN)
 U=[(x[np.ix_(indices,indices,np.minimum(np.arange(n//2+1),srcN//2))]*mask) for x in V]
 inv=lambda x:fft.irfftn(x,s=(n,n,n),norm='forward',workers=2)
 fw=lambda x:fft.rfftn(x,norm='forward',workers=2)
 uu=[inv(x) for x in U];G=[[inv(1j*k[j]*U[i]) for j in range(3)] for i in range(3)]
 omega=[G[2][1]-G[1][2],G[0][2]-G[2][0],G[1][0]-G[0][1]]
 S=[[.5*(G[i][j]+G[j][i]) for j in range(3)] for i in range(3)]
 def mean(x):return float(np.mean(x,dtype='d'))
 def dot(a,b):return sum(mean(x*y) for x,y in zip(a,b))
 def lap(x):return inv(-q*fw(x))
 SO=[sum(S[i][j]*omega[j] for j in range(3)) for i in range(3)]
 P=dot(omega,SO); st=dot(SO,SO)
 trG2=sum(G[i][j]*G[j][i] for i in range(3) for j in range(3)); den=q.copy();den[0,0,0]=1
 ph=fw(trG2)/den;ph[0,0,0]=0
 pd=-sum(mean(omega[i]*omega[j]*inv(-k[i]*k[j]*ph)) for i in range(3) for j in range(3))
 pi=mean(sum(x*x for x in omega)*trG2)/3
 visc_omega=2*nu*sum(mean(lap(omega[i])*SO[i]) for i in range(3))
 visc_strain=nu*sum(mean(omega[i]*omega[j]*lap(S[i][j])) for i in range(3) for j in range(3))
 A=[q*x for x in U]
 adv=[sum(uu[j]*G[i][j] for j in range(3)) for i in range(3)]
 F=proj([-fw(adv[i])-nu*A[i] for i in range(3)],k,q)
 D=nu*eng(A,A,n); H=P-D
 Ddot=2*nu*eng(A,F,n,q)
 Pdot=st+pd+visc_omega+visc_strain
 row={'N':n,'cut':cut,'E':.5*eng(U,U,n),'Z_mobile':.5*eng(U,U,n,q),'P':P,'D':D,'H_analytic':H,'H_from_F':eng(A,F,n),'Pdot':Pdot,'Ddot':Ddot,'Hdot':Pdot-Ddot,'strain':st,'pressure_signed':pd,'pressure_iso':pi,'pressure_aniso':pd-pi,'visc_omega':visc_omega,'visc_strain':visc_strain,'J_rate_analytic':max(H,0)**2/(eng(U,U,n,q)**3),'pressure_reduced_alias_safe':4*cut<n}
 print(json.dumps(row),flush=True,file=sys.stderr)
 return row
for n,c in [(128,31),(192,31),(192,47),(256,63)]:
 out['runs'].append(evaluate(n,c));gc.collect()
print(json.dumps(out,indent=2))

