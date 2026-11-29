"""Frequency robustness of the fixed selected control, no per-frequency retuning.
Vectorized direct integration of independent Fourier modes; their energies add.
"""
import json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
import wave_transfer as w
base=Path(__file__).parent
r=json.loads((base/'wave_results.json').read_text());s=r['chosen']['S'];T=r['chosen']['hold_time'];theta=np.pi/4
rat=np.linspace(.4,1.6,121);ks=2*np.pi*rat;N=len(ks)
K,G,*_=w.coefficients(w.start,0);q=1/(ks*np.sqrt(G[0,0]));y=np.vstack((q,np.zeros(N),-1j*ks*w.modes(w.start)[0]*K[0,0]*q,np.zeros(N)))
A=(w.start,0.);B=(s,0.);C=(s,theta);D=(s,0.);E=(w.finish,0.)
def ramp(U,V,y):
    def fun(t,z):
        (s,th),_=w.profile(t,U,V);_,G,Ki,*_=w.coefficients(s,th);z=z.reshape(4,N)
        return np.vstack((Ki@z[2:],-G@z[:2]*ks**2)).ravel()
    sol=solve_ivp(fun,(0,w.ramp_time),y.ravel(),method='DOP853',rtol=2e-10,atol=1e-11);assert sol.success
    return sol.y[:,-1].reshape(4,N)
y=ramp(A,B,y);y=ramp(B,C,y)
# Hold exact for each frequency, with global w.k restored afterwards.
for i,k in enumerate(ks):
    w.k=k;y[:,i]=w.hold(s,theta,T)@y[:,i]
y=ramp(C,D,y);y=ramp(D,E,y)
K,G,Ki,*_=w.coefficients(w.finish,0);es=.5*(abs(y[2:])**2*np.diag(Ki)[:,None]+ks**2*abs(y[:2])**2*np.diag(G)[:,None]);total=es.sum(axis=0);frac=es[1]/total
assert abs(frac[N//2]-r['chosen']['audit']['fraction_chi'])<1e-7
rows=[dict(frequency_ratio=float(x),E_phi=float(a),E_chi=float(b),E_total=float(t),fraction_chi=float(f)) for x,a,b,t,f in zip(rat,*es,total,frac)]
results=[]
for sigma in (.01,.05,.1,.2):
    weights=np.exp(-.5*((rat-1)/sigma)**2);weights[0]*=.5;weights[-1]*=.5;weights/=weights.sum();e1,e2=es@weights;results.append(dict(relative_rms_spectral_width=sigma,fraction_chi=float(e2/(e1+e2)),E_total=float(e1+e2)))
print(json.dumps(dict(status='FIXED_CONTROL_DISCRETE_FOURIER_BANDS',note='121 independent Fourier modes; Gaussian weights are incoming spectral energy, normalized on [0.4,1.6] and discretized with dk/k0=0.01. At 1% width grid is coarse; no continuum convergence claim.',S=s,hold_time=T,angle_degrees=45,spectrum=rows,packets=results),indent=2))
