import numpy as np,json
from scipy.linalg import lstsq
# Explicitly constructed adversarial Stokes-limit candidate. Targets fixed before solution.
pts=np.array([[.4,.5,.7],[1.6,.9,2.1],[2.5,2.8,.4],[4.7,1.3,4.2]])
nu=.1
dirs=np.array([[1,0,0],[-1,0,0],[0,1,0],[0,-1,0]],float); e3=np.array([0,0,1.])
ts=[0.,1.]
ws=[1.5*dirs+3*e3,1.*dirs+2*e3]
as_=[-.8*dirs-.1*e3,1.*dirs-1.*e3]
modes=[]; amps=[]; phases=[]
for i in range(-6,7):
 for j in range(-6,7):
  for k in range(-6,7):
   K=np.array([i,j,k]);K2=K@K
   if K2==0 or K2>36 or next(v for v in K if v!=0)<0:continue
   n=K/np.sqrt(K2);e=np.eye(3)[np.argmin(abs(n))];e=e-e@ n*n;e/=np.linalg.norm(e);f=np.cross(n,e)
   for a in [e,f]:
    for phase in [0.,np.pi/2]:
     modes.append(K);amps.append(a);phases.append(phase)
modes=np.array(modes);amps=np.array(amps);phases=np.array(phases);ks=np.sum(modes*modes,axis=1)
V=np.cos(pts@modes.T+phases)[:,:,None]*amps[None,:,:] # point×mode×component
mat=[];rhs=[]
for t,w,a in zip(ts,ws,as_):
 for factor,y in [(np.exp(-nu*ks*t),w),(-nu*ks*np.exp(-nu*ks*t),a)]:
  mat.append((V*factor[None,:,None]).transpose(0,2,1).reshape(12,-1));rhs.append(y.ravel())
M=np.concatenate(mat);y=np.concatenate(rhs)
coef,res,rank,sv=lstsq(M,y,cond=1e-12)
print('condition',sv[0]/sv[-1],'rank',rank,'residual',np.max(abs(M@coef-y)),'coef norm',np.linalg.norm(coef),'max u bound',np.sum(abs(coef)/np.sqrt(ks)))
data=dict(nu=nu,points=pts.tolist(),modes=modes.tolist(),amps=(amps*coef[:,None]).tolist(),phases=phases.tolist(),t_targets=ts,w_targets=[x.tolist() for x in ws],a_targets=[x.tolist() for x in as_],fit_residual=float(np.max(abs(M@coef-y))),rank=int(rank),cond=float(sv[0]/sv[-1]),u_bound=float(np.sum(abs(coef)/np.sqrt(ks))))
json.dump(data,open('constructed.json','w'))
# Exact heat traces at centers, independent sign analysis.
from scipy.linalg import eigh
T=np.arange(0,1.201,.005);w=np.einsum('tm,pmc->tpc',np.exp(-nu*T[:,None]*ks),V*coef[None,:,None]);a=np.einsum('tm,pmc->tpc',-nu*ks*np.exp(-nu*T[:,None]*ks),V*coef[None,:,None])
B=np.einsum('tpi,tpj->tij',w,a)/4;B=(B+B.transpose(0,2,1))/2
ap=w*(np.sum(w*a,axis=-1)/np.sum(w*w,axis=-1))[...,None];I=np.einsum('tpi,tpj->tij',w,ap)/4;I=(I+I.transpose(0,2,1))/2
ev,Q=np.linalg.eigh(B[0]);Q=Q[:,:2]
print('initial eigen',ev)
C=lambda M:np.linalg.eigvalsh(Q.T@M@Q)
be,ie,oe=C(B),C(I),C(B-I)
idx=np.where(be[:,0]>.002)[0]
print('first sampled opening',T[idx[0]] if len(idx) else None)
for t in [.0,.2,.4,.5,.6,.7,.8,.9,1,1.1]:
 j=round(t/.005);print(t,be[j],ie[j],oe[j],np.trace(I[j]),'point intensity',np.sum(w[j]*a[j],axis=1))
