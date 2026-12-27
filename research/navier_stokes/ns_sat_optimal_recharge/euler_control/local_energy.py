
"""Local Euler energy transport on exact rank3 initial field, refined quadrature."""
import numpy as np
from scipy import fft
import json
from euler_control import raw, cross, phys, hat, ip
def local(N):
 kk=fft.fftfreq(N)*N;k=np.stack(np.meshgrid(kk,kk,kk,indexing='ij'));k2=np.sum(k*k,axis=0);inv=np.zeros_like(k2);np.divide(1,k2,out=inv,where=k2>0)
 u=np.zeros((3,N,N,N),complex)
 for ki,z in raw():
  u[:,*(ki%N)]=z;u[:,*((-ki)%N)]=np.conjugate(z)
 up=phys(u); e=np.sum(up*up,axis=0)/2;grad=np.empty((3,3,N,N,N),float)
 for j in range(3):grad[:,j]=phys(1j*k[j]*u)
 source=np.einsum('ijxyz,jixyz->xyz',grad,grad,optimize=True)
 p_hat=hat(source)*inv;p=phys(p_hat)
 gradp=np.stack([phys(1j*k[j]*p_hat) for j in range(3)])
 grade=np.einsum('ixyz,ijxyz->jxyz',up,grad,optimize=True)
 adv=-np.sum(up*grade,axis=0);press=-np.sum(up*gradp,axis=0);dedt=adv+press
 b=hat(cross(up,phys(1j*cross(k,u))));b-=k*(np.sum(k*b,axis=0)*inv)
 bphys=phys(b);rate_direct=np.sum(up*bphys,axis=0)
 flux=(e+p)*up;divflux=phys(1j*np.sum(k*hat(flux),axis=0))
 def stats(a):return dict(mean=float(np.mean(a)),positive=float(np.mean(np.maximum(a,0))),negative_magnitude=float(np.mean(np.maximum(-a,0))),L1=float(np.mean(np.abs(a))),rms=float(np.sqrt(np.mean(a*a))),min=float(np.min(a)),max=float(np.max(a)),positive_volume_fraction=float(np.mean(a>0)))
 result=dict(N=N,E=float(np.mean(e)),advective=stats(adv),pressure=stats(press),total=stats(dedt),max_local_direct_defect=float(np.max(np.abs(dedt-rate_direct))),max_flux_div_defect=float(np.max(np.abs(dedt+divflux))),opposite_sign_volume_fraction=float(np.mean((adv*press)<0)),component_L1_cancellation_fraction=float(1-np.mean(np.abs(dedt))/(np.mean(np.abs(adv))+np.mean(np.abs(press)))),gross_total_positive_per_E=float(np.mean(np.maximum(dedt,0))/np.mean(e)),pressure_poisson_resid=float(np.max(np.abs(phys(-k2*p_hat)+source))))
 return result
if __name__=='__main__':
 for N in [32,64,96,128]:
  print(json.dumps(local(N),separators=(',',':')),flush=True)
