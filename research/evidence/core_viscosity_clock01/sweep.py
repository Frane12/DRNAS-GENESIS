import numpy as np
from scipy import fft,ndimage
from pathlib import Path
import json,sys
from concurrent.futures import ProcessPoolExecutor

def cross(a,b):
 return np.array([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
def run(args):
 n,dt,nu,family,end=args
 x=np.arange(n)*2*np.pi/n; x,y,z=x[:,None,None],x[None,:,None],x[None,None,:]
 k=fft.fftfreq(n,1/n); kz=fft.rfftfreq(n,1/n); k=np.array(np.broadcast_arrays(k[:,None,None],k[None,:,None],kz[None,None,:])); k2=(k*k).sum(0); inv=np.divide(1.,k2,where=k2>0,out=np.zeros_like(k2)); band=np.max(abs(k),axis=0); mask=band<n/3-1e-9
 def F(a): return fft.rfftn(a,axes=(-3,-2,-1),workers=1)
 def I(a): return fft.irfftn(a,s=(n,)*3,axes=(-3,-2,-1),workers=1)
 def proj(a):return mask*(a-k*((a*k).sum(0)*inv))
 def blob(x,y,z):
  cx,cy,cz=np.cos(x),np.cos(y),np.cos(z); sx,sy,sz=np.sin(x),np.sin(y),np.sin(z); b=np.exp(-(2-cx-cy)/.72**2-(1-cz)/.92**2)
  return np.array([-sx*cy*cz-2.8*sy*b,-cx*sy*cz+2.8*sx*b,2*cx*cy*sz])
 u=blob(x,y,z)
 if family=='triad': u=np.array(np.broadcast_arrays(4*np.sin(y)+.5*np.cos(z),.5*np.sin(z),4*(np.cos(x)+np.sin(x)*np.sin(y))))
 if family=='asym': u+=.65*blob(x-1.1,y-.8,z+.55)+np.array(np.broadcast_arrays(.4*np.sin(2*y+z),.3*np.cos(x+2*z),.3*np.sin(x-y)))
 v=proj(F(u)); v[:,0,0,0]=0; h=np.exp(-nu*dt*k2/2); weights=np.ones(n//2+1)*2;weights[[0,-1]]=1
 def rhs(v):return proj(F(cross(I(v),I(1j*cross(k,v)))))
 def obs(t,v):
  wh=1j*cross(k,v); w=I(wh); m=np.sqrt((w*w).sum(0)); ix=np.unravel_index(m.argmax(),m.shape); M=m[ix]; xi=w[(slice(None),)+ix]/M
  A=I(1j*v[:,None]*k[None,:]); S=(A+A.swapaxes(0,1))/2; q=(np.abs(wh)**2*weights).sum(0); E=(abs(v)**2*weights).sum()/(2*n**6); Z=q.sum()/(2*n**6); D=(q*k2).sum()/n**6
  P=np.einsum('i...,ij...,j...->...',w,S,w).mean(); sig=float(xi@S[(slice(None),slice(None))+ix]@xi); lw=I(-k2*wh)[(slice(None),)+ix]; visc=float(nu*xi@lw)
  src=np.einsum('ij...,ji...->...',A,A); ph=mask*F(src)*inv; H=I(-k[:,None]*k[None,:]*ph); hsig=float(xi@H[(slice(None),slice(None))+ix]@xi)
  lapA=I(-k2*(1j*v[:,None]*k[None,:])); lapS=(lapA+lapA.swapaxes(0,1))/2; lapSig=float(nu*xi@lapS[(slice(None),slice(None))+ix]@xi)
  se=S[(slice(None),slice(None))+ix]@xi; perp=se-sig*xi; dsig=-sig**2+perp@perp-hsig+lapSig+2*nu*(lw-xi*(xi@lw))@se/M
  L=np.linalg.eigvalsh(np.moveaxis(S,(0,1),(-2,-1)))[...,-1]; il=np.unravel_index(L.argmax(),L.shape)
  e=np.linalg.eigh(S[(slice(None),slice(None))+il])[1][:,-1]; om=w[(slice(None),)+il]; rot=np.linalg.norm(np.cross(om,e))**2/4; pL=-float(e@H[(slice(None),slice(None))+il]@e); dL=float(nu*e@lapS[(slice(None),slice(None))+il]@e)
  b=np.eye(3)[np.argmin(abs(xi))]; b-=xi*(xi@b); b/=np.linalg.norm(b); c=np.cross(xi,b); theta=np.linspace(0,2*np.pi,24,endpoint=False); dirs=np.concatenate([np.cos(theta)[:,None]*b+np.sin(theta)[:,None]*c,[xi,-xi]],axis=0); rs=np.linspace(0,np.pi,129); coords=np.asarray(ix)[:,None,None]+dirs.T[:,:,None]*rs[None,None,:]/(2*np.pi/n); vals=ndimage.map_coordinates(m,coords,order=1,mode='grid-wrap'); exits=[]
  for line in vals:
   ii=np.flatnonzero(line<.5*M); exits.append(float(rs[ii[0]-1]+(rs[ii[0]]-rs[ii[0]-1])*(.5*M-line[ii[0]-1])/(line[ii[0]]-line[ii[0]-1])) if len(ii) and ii[0]>0 else None)
  r50=np.sqrt(np.mean(np.square(exits[:24]))) if all(a is not None for a in exits[:24]) else None; h50=sum(exits[-2:]) if all(a is not None for a in exits[-2:]) else None
  return dict(t=t,E=float(E),Z=float(Z),P=float(P),nuD=float(nu*D),Zrate=float(P-nu*D),M=float(M),sigma=sig,visc_M=visc,Mrate_material=float(sig*M+visc),pressure_sigma=-hsig,visc_sigma=lapSig,Dsigma=float(dsig),L=float(L[il]),rotation_L=float(rot),pressure_L=pL,diffusion_L=dL,r50=r50,h50=h50,peak_index=list(map(int,ix)),L_index=list(map(int,il)),tail=float(q[band>=.8*(n/3)].sum()/q.sum()),div=float(np.max(abs((v*k).sum(0)))/n**3),CFL=float(dt*np.sqrt((I(v)**2).sum(0)).max()/(2*np.pi/n)))
 rows=[]; steps=round(end/dt); stride=round(.02/dt)
 for i in range(steps+1):
  if i%stride==0 or i==steps:rows.append(obs(i*dt,v))
  if i<steps:
   mid=h*(v+dt/2*rhs(v));v=h*(h*v+dt*rhs(mid))
 def peaks(key):
  a=np.array([r[key] for r in rows]); ts=np.array([r['t'] for r in rows]); return [[float(ts[i-1]),float(ts[i+1])] for i in range(1,len(a)-1) if a[i]>a[i-1] and a[i]>a[i+1]]
 def crossings(key):return [[a['t'],b['t']] for a,b in zip(rows,rows[1:]) if a[key]>0 and b[key]<=0]
 def refed(key):return [[a['t'],b['t']] for a,b in zip(rows,rows[1:]) if a[key]<0 and b[key]>=0]
 ts=np.array([r['t'] for r in rows]); E=np.array([r['E'] for r in rows]); Z=np.array([r['Z'] for r in rows]); zr=np.array([r['Zrate'] for r in rows]);
 summary=dict(n=n,dt=dt,nu=nu,family=family,end=end,E0=E[0],Z0=Z[0],M0=rows[0]['M'],Zrate0=zr[0],Mrate0=rows[0]['Mrate_material'],Zcross=crossings('Zrate'),Zrefeed=refed('Zrate'),Mpeaks=peaks('M'),Mrate_cross=crossings('Mrate_material'),Mrefeed=refed('Mrate_material'),energy_resid=float(abs(E[-1]-E[0]+2*nu*np.trapezoid(Z,ts))/E[0]),enstrophy_resid=float(abs(Z[-1]-Z[0]-np.trapezoid(zr,ts))/Z[0]),max_tail=max(r['tail'] for r in rows),max_div=max(r['div'] for r in rows),max_CFL=max(r['CFL'] for r in rows),peak_changes=sum(a['peak_index']!=b['peak_index'] for a,b in zip(rows,rows[1:])),L_changes=sum(a['L_index']!=b['L_index'] for a,b in zip(rows,rows[1:])),max_diffusion_L=max(r['diffusion_L'] for r in rows))
 p=Path(__file__).parent; name=f'{family}-{n}-{nu:g}-{dt:g}';(p/(name+'.json')).write_text(json.dumps({'summary':summary,'trace':rows},indent=1));return summary
if __name__=='__main__':
 ns=list(map(int,sys.argv[1:])) or [24,32]; tasks=[(n,.01 if n<=24 else .005,nu,fam,.8) for n in ns for nu in [1,.5,.25,.125,.08,.0625] for fam in ['base','asym']]
 with ProcessPoolExecutor(max_workers=4) as ex:
  for s in ex.map(run,tasks):print(json.dumps(s),flush=True)
