"""Replays only accepted field/particle states to audit unprojected RHS using
separate interpolation of field and gradients (avoids interpolating native quadratic product)."""
from pathlib import Path
src=Path('joint_zone_band.py').read_text().split('data=dict(N=N,dt=dt,nu=nu,radial=rad')[0]
exec(src)
r=json.load(open(f'joint_{N}_{str(dt).lstrip("0")}.json'))['rows'];times=[a['t'] for a in r];t=0;data=[]
def audit(u,p,x):
 ud,v=rhs(u);wh=curl(u);w=ip(real(wh),p);g=ip(grad(u),p);S=(g+g.swapaxes(0,1))/2;vis=nu*ip(real(-k2*wh),p);a0=np.einsum('ijn,jn->in',S,w)+vis
 ap=ip(real(curl(ud)),p)+np.einsum('ijn,jn->in',ip(grad(wh),p),ip(v,p));B0=pmat(w,a0);Bk=pmat(w,ap)
 return dict(t=x['t'],Z=Z(u),G_error=float(np.max(abs(pmat(w,w)/2-np.array(x['local_full_G'])))),Bk_error=float(np.max(abs(Bk-np.array(x['local_full_B'])))),B0=B0.tolist(),Bk=Bk.tolist(),B0_native_difference=float(np.max(abs(B0-np.array(x['local_full_phys_B'])))))
for x in r[1:]:
 end=x['t']
 while t<end-1e-11:
  h=min(dt,end-t);u,p=step(u,p,h);t+=h
 if x['event'] or abs(t-.325)<1e-8:
  z=audit(u,p,x);data.append(z);print(N,dt,t,np.trace(z['B0'],axis1=-2,axis2=-1),np.trace(z['Bk'],axis1=-2,axis2=-1),z['G_error'],z['Bk_error'],flush=True)
json.dump(data,open(out,'w'))
