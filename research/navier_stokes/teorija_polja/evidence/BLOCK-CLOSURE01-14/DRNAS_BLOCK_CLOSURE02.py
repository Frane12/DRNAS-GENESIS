import numpy as np, json
from scipy.integrate import solve_ivp
from scipy.special import jv
from math import sqrt
# Exact invariant class of 3D periodic NS: u=(e^(-nu*t)sin y,0,3 Im(e^(ix) f(y,t))).
# f_t=-i e^(-nu*t)sin(y) f + nu(f_yy-f), f(y,0)=1.
# Fourier coefficients: f'_n= a(t)/2*(f_{n+1}-f_{n-1})-nu*(1+n²)f_n.
def run(N,nu,T,rtol=1e-10):
 n=np.arange(-N,N+1); f0=np.zeros(2*N+1); f0[N]=1
 def rhs(t,f):
  g=np.pad(f,(1,1)); return np.exp(-nu*t)/2*(g[2:]-g[:-2])-nu*(1+n*n)*f
 ts=np.linspace(0,T,1001)
 sol=solve_ivp(rhs,(0,T),f0,t_eval=ts,rtol=rtol,atol=rtol*.01,method='DOP853'); assert sol.success
 f=sol.y; E=.25*np.exp(-2*nu*ts)+2.25*np.sum(f*f,axis=0); D=.5*np.exp(-2*nu*ts)+4.5*np.sum((1+n*n)[:,None]*f*f,axis=0)
 ed=[]; flux=[]
 for i,t in enumerate(ts):
  g=rhs(t,f[:,i]); ed.append(abs(-.5*nu*np.exp(-2*nu*t)+4.5*np.dot(f[:,i],g)+nu*D[i]))
 for L in (2,4,8,16,32):
  sel=1+n*n>=L*L; tail=2.25*np.sum(f[sel]**2,axis=0); r=L*tail/E[0]; im=int(np.argmax(r));
  # Independent boundary-only flux, with high-block self-transport cancelling.
  J=2.25*np.exp(-nu*ts)*(f[N-L]*f[N-L+1]-f[N+L]*f[N+L-1]); defects=[]
  for i,t in enumerate(ts):
   df=rhs(t,f[:,i]); d_tail=4.5*np.dot(f[sel,i],df[sel]); diss=4.5*np.sum((1+n[sel]**2)*f[sel,i]**2)
   defects.append(abs(d_tail-J[i]+nu*diss))
  flux.append(dict(boundary_flux_defect=float(max(defects)),max_positive_boundary_flux=float(max(0,J.max())),L=L,peak_ratio=float(r[im]),peak_t=float(ts[im]),final_ratio=float(r[-1]),euler_final_ratio=float(.9*L*(1-np.sum(jv(n[~sel],T)**2))),boundary_max=float(np.max(abs(f[[0,-1]])))))
 return dict(N=N,nu=nu,T=T,rtol=rtol,E0=float(E[0]),Efinal=float(E[-1]),energy_loss_fraction=float(1-E[-1]/E[0]),max_energy_identity_defect=float(max(ed)),ratios=flux)
if __name__=='__main__':
 out=[run(N,nu,48,rtol) for N,nu,rtol in [(80,1e-6,1e-10),(120,1e-6,1e-10),(120,1e-6,1e-12),(120,1e-4,1e-10),(120,1e-3,1e-10)]]
 # Euler-vs-viscous L2 error bound in spatial mean: (3/sqrt(2))*nu*(T+T^2+T^3/3).
 for row in out:
  T=row['T']; nu=row['nu']; err=3/sqrt(2)*nu*(T+T*T+T**3/3)
  for item in row['ratios']:
   L=item['L']; euler_tail=item['euler_final_ratio']*2.5/L
   item['analytic_lower_estimate']=L*max(0,sqrt(2*euler_tail)-err)**2/(2*2.5)
 json.dump(out,open('/mnt/data/DRNAS_BLOCK_CLOSURE02_results.json','w'),indent=2)
 for r in out: print(r['N'],r['nu'],r['rtol'],r['energy_loss_fraction'],r['max_energy_identity_defect'],[(i['L'],round(i['peak_ratio'],6),round(i['analytic_lower_estimate'],6)) for i in r['ratios']])
