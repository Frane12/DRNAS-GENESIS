import json, math
from fractions import Fraction as F
from random import Random
import numpy as np
from scipy.fft import fftn, ifftn, fftfreq
from pathlib import Path
r=Random(416); checks=0
for _ in range(3000):
    a=[F(r.randrange(20),r.randrange(1,10)) for i in range(3)]
    T=sum(a); R2=sum(x*x for x in a)
    A=(4*T*T-2*R2)/15
    assert A==2*T*T/9-F(2,15)*sum((x-T/3)**2 for x in a); checks+=1
    assert 0<=A<=2*T*T/9; checks+=1
    assert A>=2*T*T/15; checks+=1
rows=[]
for seed in (416,417,418):
 for n in (16,24):
    rng=np.random.default_rng(seed); k=np.array(np.meshgrid(*([fftfreq(n,1/n)]*3),indexing='ij')); x=np.sum(k*k,axis=0); safe=np.maximum(x,1); mask=np.max(abs(k),axis=0)<n/3
    proj=lambda a:(a-k*np.sum(k*a,axis=0)/safe)*mask
    ft=lambda a:fftn(a,axes=(-3,-2,-1),norm='forward')
    inv=lambda a:ifftn(a,axes=(-3,-2,-1),norm='forward').real
    uhat=proj(ft(rng.normal(size=(3,n,n,n))))*np.exp(-x/9); uhat[:,0,0,0]=0
    if seed==418: uhat=proj(uhat*np.array([3.,1.,.1])[:,None,None,None])
    u=inv(uhat); u/=np.sqrt(np.mean(np.sum(u*u,axis=0))); uhat=ft(u)
    v=u.reshape(3,-1); R=v@v.T/v.shape[1]; T=np.trace(R)
    omega=inv(1j*np.cross(k,uhat,axis=0)); N=proj(ft(np.cross(u,omega,axis=0)))
    Na=-proj(ft(sum(u[i]*inv(1j*k[i]*uhat) for i in range(3))))
    force=np.sum(abs(N)**2,axis=0); a=np.einsum('i...,ij,j...->...',k,R,k)/safe; cap=x*a*np.maximum(T-a,0)
    assert np.max(force-cap)<1e-12
    op=float(np.sqrt(np.sum(abs(N-Na)**2))); assert op<1e-12
    for K in (2,3,4):
      W=np.clip((x/K**2-1)/3,0,1); B=(x>=(K/2)**2); H=W-1/16*B-15/16
      J=float(np.real(np.sum(np.conj(uhat)*H*N))); test=np.sqrt(np.sum(abs(uhat[:,x<(2*K)**2])**2))
      bound=float(test*np.sqrt(np.sum(H*H*cap))); actual=float(test*np.sqrt(np.sum(H*H*force))); assert abs(J)<=actual+1e-12<=bound+2e-12
      old=float(test*T*np.sqrt(np.sum(H*H*x)))
      rows.append(dict(seed=seed,n=n,K=K,J=J,bound=bound,old=old,ratio=bound/old,operator_defect=op,energy_cancel=float(abs(np.real(np.sum(np.conj(uhat)*N)))),pointwise_violation=float(max(0,np.max(force-cap)))))
summary=dict(exact_checks=checks,states=6,diagnostics=len(rows),max_operator_defect=max(a['operator_defect'] for a in rows),max_energy_cancel=max(a['energy_cancel'] for a in rows),max_violation=max(a['pointwise_violation'] for a in rows),cap_ratio_range=[min(a['ratio'] for a in rows),max(a['ratio'] for a in rows)],max_actual_over_cap=max(abs(a['J'])/a['bound'] for a in rows),scope='synthetic T3 instantaneous RHS only; independent grids not convergence or DNS evolution')
print(json.dumps(summary)); Path(__file__).with_name('result.json').write_text(json.dumps(dict(summary=summary,rows=rows),indent=2)+'\n')
