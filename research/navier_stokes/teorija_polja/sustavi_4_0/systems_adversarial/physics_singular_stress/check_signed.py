#!/usr/bin/env python3
"""Independent full-field cubic directional derivative of P at native saved states."""
import numpy as np, pathlib as P, csv, re, json, sys
root=P.Path(__file__).parent
rows=[]
def cross(a,b):return np.stack([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
for rel in sys.argv[1:] or ['signed80half']:
 p=root/rel;hist={int(r['step']):r for r in csv.DictReader(open(p/'history.csv'))}
 pm=dict(re.findall(r'^(N|K|nu)=(.+)$',(p/'parameters.txt').read_text(),re.M)); K=int(pm['K']); nu=float(pm['nu']); n=int(pm['N'])
 kz,ky,kx=np.meshgrid(np.fft.fftfreq(n,1/n),np.fft.fftfreq(n,1/n),np.fft.rfftfreq(n,1/n),indexing='ij')
 k=[kx,ky,kz]; k2=sum(z*z for z in k); mask=(abs(kx)<=K)&(abs(ky)<=K)&(abs(kz)<=K)
 fft=lambda x:np.fft.rfftn(x,axes=(-3,-2,-1),norm='forward')
 inv=lambda x:np.fft.irfftn(x,s=(n,n,n),axes=(-3,-2,-1),norm='forward')
 grad=lambda h:np.stack([inv(1j*z*h) for z in k],axis=1)
 idx=np.arange(-K,K+1)%n;ix=np.arange(K+1)
 for m in csv.DictReader(open(p/'fields.csv')):
  raw=np.fromfile(p/m['file'],dtype='<f8').reshape((2*K+1,2*K+1,K+1,4,2))
  h=np.zeros((4,n,n,n//2+1),complex)
  h[:,idx[:,None,None],idx[None,:,None],ix[None,None,:]]=(raw[...,0]+1j*raw[...,1]).transpose(3,0,1,2)
  u=inv(h[:3]);A=grad(h[:3]);S=(A+A.swapaxes(0,1))/2;w=inv(1j*cross(k,h[:3]))
  conv=-fft(np.einsum('j...,ij...->i...',u,A))*mask
  pres=-1j*np.stack([z*h[3] for z in k])
  visc=-nu*k2*h[:3]
  def deriv(v):
   z=grad(v);dw=inv(1j*cross(k,v))
   # For any direction v (including a gradient), derivative of cubic P.
   return float(np.mean(2*np.einsum('i...,ij...,j...->...',dw,S,w)+np.einsum('i...,ij...,j...->...',w,z,w)))
  rr=hist[int(m['k'])]
  wt=np.ones_like(k2)*2;wt[...,0]=1;wt[...,-1]=1
  ip=lambda a,b:float(np.sum(wt*np.real(np.sum(np.conj(a)*b,axis=0))))
  vel=h[:3];N=conv+pres
  X=ip(vel,k2*vel);A2=ip(k2*vel,k2*vel);M=ip(k2*vel,k2*k2*vel);K2=A2/X
  f=ip(k2*vel,N);g=ip(k2*k2*vel,N)
  kn=2*(g-K2*f)/X;kv=-2*nu*(M/X-K2*K2)
  kdirect=float(rr['Ddot'])/(nu*X)-K2*2*float(rr['Y'])/X
  q=inv(k2*h[3])
  pnorm=float(np.sqrt(np.sum(wt*abs(h[3])**2)));qnorm=float(np.sqrt(np.mean(q*q)))
  omegasq=np.sum(w*w,axis=0);piso=float(np.mean(q*omegasq)/3)
  geomnorm=float(np.sqrt(np.mean(omegasq*omegasq)))


  vals={s:deriv(v) for s,v in [('conv',conv),('pressure',pres),('visc',visc)]}
  vals['total']=sum(vals.values());vals['total_direct']=deriv(conv+pres+visc)
  r={'path':rel,'file':m['file'],'t':float(m['t']),'native':vals,'saved_Pdot':float(rr['Pdot']),'saved_diff':vals['total']-float(rr['Pdot']),'K2':K2,'K2_rate_nonlinear':kn,'K2_rate_viscous':kv,'K2_rate_native':kdirect,'K2_rate_error':kn+kv-kdirect,'p_rms':pnorm,'q_rms':qnorm,'pressure_effective_wavenumber':float(np.sqrt(qnorm/pnorm)),'pressure_iso':piso,'pressure_deviatoric':vals['pressure']-piso,'pressure_normalized_work':vals['pressure']/(qnorm*geomnorm)}
  if 'Pdot_pressure' in rr:
   r['channel_saved_differences']={s:vals[s]-float(rr[key]) for s,key in [('conv','Pdot_conv_cut'),('pressure','Pdot_pressure'),('visc','Pdot_visc')]}
  if 'Pdot_pressure_iso' in rr:
   r['internal_split_saved_differences']={'iso':piso-float(rr['Pdot_pressure_iso']),'dev':vals['pressure']-piso-float(rr['Pdot_pressure_dev'])}
  rows.append(r);print(r,flush=True)
(root/('signed_check_'+('_'.join(sys.argv[1:]) or 'signed80half')+'.json')).write_text(json.dumps(rows,indent=2)+'\n')
