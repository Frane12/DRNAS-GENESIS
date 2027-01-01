"""Positive material quadrature for three rings, independent of signed
spectral tags. Replays same native velocity path from identical initial data.
Cubic periodic interpolation at particles, checked against spectral labels."""
from rings3d import *
from scipy.ndimage import map_coordinates
from numpy.polynomial.legendre import leggauss
def initial_weights(points,cfg):
 z=[];aa=cfg['a']*1.35;R=cfg['R']
 for c,n in zip(cfg['c'],cfg['n']):
  d=points-c[:,None];ax=n@d;rad=d-n[:,None]*ax
  s=((np.sum(rad*rad,0)-R*R)/(2*R*aa))**2+(ax/aa)**2
  z.append(6*np.e*bump(s))
 z=np.array(z);return z/(1+z.sum(0))
def particle_set(cfg,nt,nr,np_,volume):
 root,w=leggauss(nr);rho=(root+1)/2;wr=w/2
 theta=np.arange(nt)*2*np.pi/nt;phi=np.arange(np_)*2*np.pi/np_
 TH,RR,PH=np.meshgrid(theta,rho,phi,indexing='ij')
 dW=(np.broadcast_to(wr[None,:,None],TH.shape)*RR*(2*np.pi/nt)*(2*np.pi/np_)*cfg['R']*(1.35*cfg['a'])**2).ravel()/volume
 points=[];weights=[]
 for i,(c,n) in enumerate(zip(cfg['c'],cfg['n'])):
  e=np.cross(n,[0,0,1.]);e/=np.linalg.norm(e);f=np.cross(n,e)
  xi=1.35*cfg['a']*RR*np.cos(PH);z=1.35*cfg['a']*RR*np.sin(PH);rad=np.sqrt(np.maximum(cfg['R']**2+2*cfg['R']*xi,0))
  # for widened soft mask, r² may clip on axis; true integration domain r²>=0.
  valid=cfg['R']**2+2*cfg['R']*xi>0
  pp=c[:,None]+(e[:,None]*np.cos(TH).ravel()+f[:,None]*np.sin(TH).ravel())*rad.ravel()+n[:,None]*z.ravel()
  ww=dW*initial_weights(pp,cfg)[i]*valid.ravel()
  points.append(pp);weights.append(ww)
 return np.concatenate(points,1),np.array(weights).ravel(),len(dW)
def interp(g,field,x,order=3):
 coords=(x%g.period[:,None])*np.array(g.shape)[:,None]/g.period[:,None]
 f=field.reshape((-1,*g.shape));return np.array([map_coordinates(z,coords,order=order,mode='grid-wrap',prefilter=True) for z in f]).reshape((*field.shape[:-3],x.shape[1]))
def vel(g,s,p):return interp(g,s.u,p)
def positive_pressure(g,s,p,sets,offsets,metrics,padfactor=4):
 # Positive Eulerian source masks centered on the measured material centroids.
 # Positive Lagrangian quadrature at receivers; no use of signed spectral labels.
 gp=Mesh(padfactor*g.K+3,g.lens,limit=g.K);shape=gp.shape
 A=gp.gradient(s.a);S=sym(A);w=gp.real(s.w);q=np.sum(S*S,axis=(0,1))-np.sum(w*w,0)/2;wp=interp(gp,w,p)
 coords=gp.phase/g.lens[:,None,None,None];cent=np.array(metrics[-1]['centroid'])
 kk=[np.fft.fftfreq(int(n),1/int(n)) for n in shape];kk[-1]=np.fft.rfftfreq(int(shape[-1]),1/int(shape[-1]));k=np.array(np.meshgrid(*kk,indexing='ij'))*g.lens[:,None,None,None];K2=np.sum(k*k,0);iq=np.divide(1.,K2,out=np.zeros_like(K2),where=K2>0)
 f=lambda x:fft.rfftn(x,axes=AX,norm='forward');inv=lambda h:fft.irfftn(h,s=shape,axes=AX,norm='forward')
 def receive(H):
  val=-wp[:,None]*interp(gp,H,p)*wp[None,:]
  ans=[]
  for j,(_,weights,n) in enumerate(sets):
   aa,bb=offsets[j:j+2]
   ans.append(np.sum(val[:,:,aa:bb].reshape(3,3,3,n)*weights.reshape(1,1,3,n),axis=-1).transpose(2,0,1))
  return np.stack(ans)
 hfull=f(q);direct=receive(inv(-k[:,None]*k[None,:]*iq*hfull))
 out=[]
 for width in (.7,1.0):
  masks=[]
  for c in cent:
   dx=coords-c[:,None,None,None];dx-=g.period[:,None,None,None]*np.rint(dx/g.period[:,None,None,None])
   masks.append(4*np.exp(-np.sum(dx*dx,0)/(2*width**2)))
  masks=np.array(masks);masks/=1+masks.sum(0);M=np.concatenate([masks,1-masks.sum(0)[None]])
  vals=[]
  for mu in M:
   hh=f(mu*q);vals.append(receive(inv(-k[:,None]*k[None,:]*iq*hh)))
  mat=np.stack(vals,axis=2) # quadrature,receiver,source,i,j
  out.append(dict(width=width,pressure=mat.tolist(),closure=float(np.max(abs(mat.sum(2)-direct))),min_mask=float(M.min()),quadrature_difference=float(np.max(abs(mat[0]-mat[1])))))
 return dict(direct=direct.tolist(),spatial_origin_controls=out,padfactor=padfactor)

def run(N,nu,gamma,T,dt,cfl,sample,out,pressure=False,pressure_stride=2,rich=False):
 g=Mesh([N]*3,[1.,1.,1.]);a,_,x,meta=init(g,gamma);cfg=config(gamma);vol=float(np.prod(g.period));quadratures=[[36,12,16],[48,16,24]] if rich else [[16,6,10],[24,8,12]];sets=[particle_set(cfg,*q,vol) for q in quadratures]
 p=np.concatenate([q[0] for q in sets]+[x],axis=1);p%=g.period[:,None];counts=[s[0].shape[1] for s in sets];offsets=np.cumsum([0]+counts);rows=[];t=0.;steps=0;i=0;begin=time.time()
 def save():Path(out).write_text(json.dumps(dict(N=N,nu=nu,gamma=gamma,T=T,dt=dt,cfl=cfl,sample=sample,meta=meta,quadratures=quadratures,rows=rows,steps=steps,elapsed=time.time()-begin),separators=(',',':'),allow_nan=False))
 while True:
  s=Stage(g,a,nu);v=g.point(a,x)
  if t>=i*sample-1e-10 or t>=T-1e-10:
   i+=1;up=interp(g,s.u,p);wp=interp(g,s.omega,p);Ap=interp(g,s.A,p);Sp=sym(Ap)
   E=np.sum(up*up,0)/2;Z=np.sum(wp*wp,0)/2;P=np.einsum('ip,ijp,jp->p',wp,Sp,wp);q=np.einsum('ijp,jip->p',Ap,Ap);metrics=[]
   for j,(_,w,n) in enumerate(sets):
    a0,b0=offsets[j:j+2];w=w.reshape(3,n);pp=p[:,a0:b0].reshape(3,3,n);cent=[]
    for ax in range(3):cent.append(np.angle(np.sum(w*np.exp(1j*pp[ax]*g.lens[ax]),axis=1))/g.lens[ax])
    def calc(y):return np.sum(w*y[a0:b0].reshape(3,n),axis=1).tolist()
    metrics.append(dict(mass=w.sum(1).tolist(),E=calc(E),Z=calc(Z),P=calc(P),q=calc(q),centroid=np.array(cent).T.tolist()))
   delta=p[:,-3:]-x;delta-=g.period[:,None]*np.rint(delta/g.period[:,None])
   row=dict(t=t,metrics=metrics,marker_interpolation_error=np.sqrt(np.sum(delta*delta,0)).tolist(),marker=x.tolist());
   if pressure and ((i-1)%pressure_stride==0 or t>=T-1e-10):row['positive_pressure']=positive_pressure(g,s,p,sets,offsets,metrics)
   rows.append(row);save()
   print(N,t,'fine P',metrics[1]['P'],'fine Z',metrics[1]['Z'],'marker err',row['marker_interpolation_error'],'elapsed',time.time()-begin,flush=True)
  if t>=T-1e-10:break
  speed=float(np.max(np.sum(abs(s.u)*(g.K*g.lens)[:,None,None,None],axis=0)));h=min(dt,cfl/max(speed,1e-12),.6/(nu*max(g.q)),T-t,i*sample-t)
  if h<1e-11:raise RuntimeError('step underflow')
  k1=vel(g,s,p)
  b0=a+h*s.R/2;b=Stage(g,b0,nu);k2=vel(g,b,p+h*k1/2);v2=g.point(b0,x+h*v/2)
  c0=a+h*b.R/2;c=Stage(g,c0,nu);k3=vel(g,c,p+h*k2/2);v3=g.point(c0,x+h*v2/2)
  d0=a+h*c.R;d=Stage(g,d0,nu);k4=vel(g,d,p+h*k3);v4=g.point(d0,x+h*v3)
  a=g.project(a+h*(s.R+2*b.R+2*c.R+d.R)/6)
  p=(p+h*(k1+2*k2+2*k3+k4)/6)%g.period[:,None];x=(x+h*(v+2*v2+2*v3+v4)/6)%g.period[:,None];t+=h;steps+=1
 save()
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--N',type=int,required=True);p.add_argument('--nu',type=float,default=.005);p.add_argument('--gamma',type=float,default=3.);p.add_argument('--T',type=float,default=1.6);p.add_argument('--dt',type=float,default=.012);p.add_argument('--cfl',type=float,default=.55);p.add_argument('--sample',type=float,default=.2);p.add_argument('--out',required=True);p.add_argument('--pressure',action='store_true');p.add_argument('--pressure-stride',type=int,default=2);p.add_argument('--rich',action='store_true');run(**vars(p.parse_args()))
