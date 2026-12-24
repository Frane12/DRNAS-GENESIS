import numpy as np, scipy.fft as fft, sys, json, csv, argparse, time
from pathlib import Path
nu=1e-8
AX=(-3,-2,-1)
def cross(a,b):
 return np.stack((a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]))
class Grid:
 def __init__(self,n,workers=2):
  self.n=n; self.workers=workers
  f=np.rint(fft.fftfreq(n)*n).astype(float); self.f=f
  self.k=np.array(np.meshgrid(f,f,f,indexing='ij')); self.k2=np.sum(self.k*self.k,axis=0); self.ki=np.divide(1,self.k2,out=np.zeros_like(self.k2),where=self.k2>0)
 def fwd(self,v): return fft.fftn(v,axes=AX,norm='forward',workers=self.workers)
 def inv(self,v): return fft.ifftn(v,axes=AX,norm='forward',workers=self.workers).real
 def curl(self,v): return 1j*cross(self.k,v)
 def project(self,v): return v-self.k*(np.sum(self.k*v,axis=0)*self.ki)
 def nonlinear(self,u): return self.project(self.fwd(cross(self.inv(u),self.inv(self.curl(u)))))
def initial(g):
 u=np.zeros((3,g.n,g.n,g.n),complex)
 for k,v in [((3,0,0),[0,-3j,3]),((0,4,0),[-4j,0,4]),((3,4,0),[-.04j,.03j,-.05]),((0,0,2),[.002,.002j,0])]:
  u[(slice(None),)+tuple(x%g.n for x in k)]=v;u[(slice(None),)+tuple(-x%g.n for x in k)]=np.conj(v)
 return u
def dot(a,b): return float(np.vdot(a,b).real)
def embed(u,g,h):
 out=np.zeros((3,h.n,h.n,h.n),complex); f=g.f.astype(int)%h.n
 out[np.ix_(np.arange(3),f,f,f)]=u;return out
def energy(u,g):
 spec=np.sum(abs(u)**2,axis=0);return .5*float(spec.sum()),float((g.k2*spec).sum()),nu*float((g.k2**2*spec).sum())
def diag(u,g,cut):
 h=Grid(fft.next_fast_len(4*cut+2),g.workers);u=embed(u,g,h);k=h.k;k2=h.k2
 a=k2*u;v=h.inv(u);om=h.inv(h.curl(u));ar=h.inv(a);b=h.nonlinear(u);br=h.inv(b);w=b-nu*a;wr=h.inv(w)
 E,Z,D=energy(u,h);P=dot(a,b);H=P-D
 # exact all-output continuum tangent of polynomial field: no retained-mode mask
 adj=h.fwd(cross(om,ar))+h.curl(h.fwd(cross(ar,v)))
 shells=np.sum((np.conj(b)*(k2*b+adj)).real,axis=0)
 Pn=float(shells.sum());Pt=dot(k2*w,b)+float(np.mean(np.sum(ar*(cross(wr,om)+cross(v,h.inv(h.curl(w)))),axis=0)))
 Dt=2*nu*dot(a,k2*w);Ht=Pt-Dt
 # independently reconstruct strain and pressure Hessian
 grad=np.stack([h.inv(1j*k[j]*u) for j in range(3)],axis=1) # i,j
 S=.5*(grad+grad.swapaxes(0,1));So=np.einsum('ijxyz,jxyz->ixyz',S,om)
 strain=float(np.mean(np.sum(So**2,axis=0)));pressure_source=np.einsum('ijxyz,jixyz->xyz',grad,grad);ph=h.fwd(pressure_source)*h.ki
 press=0.;iso=0.;geo_eps=.1348250064;gg=np.sum(om**2,axis=0);xi=om/np.sqrt(np.maximum(gg,geo_eps));al=np.einsum('ixyz,ijxyz,jxyz->xyz',xi,S,xi);sv=np.einsum('ijxyz,jxyz->ixyz',S,xi)-al*xi;ss=np.sum(sv**2,axis=0);ptr=-pressure_source+np.mean(pressure_source);p_par=np.zeros_like(gg);p_norm2=np.zeros_like(gg)
 for i in range(3):
  for j in range(3):
   hp=h.inv(-k[i]*k[j]*ph);press-=float(np.mean(om[i]*om[j]*hp));hp0=hp-(ptr/3 if i==j else 0);p_par+=xi[i]*xi[j]*hp0;p_norm2+=hp0**2
 iso=float(np.mean(np.sum(om**2,axis=0)*pressure_source/3));gx=np.clip((gg-geo_eps)/geo_eps,0,1);chi=gx*gx*(3-2*gx);geom_ax=float(np.mean(chi*.5*al**2));geom_trans=float(np.mean(chi*(5/12)*ss));geom_vort=float(np.mean(chi*gg/12));geom_press=float(np.mean(chi*(5/12)*(p_par+np.sqrt(p_norm2+geo_eps**2))));Rraw=geom_ax+geom_trans+geom_vort+geom_press
 T1=0.
 for j in range(3):
  q=h.inv(1j*k[j]*h.curl(u));T1+=float(np.mean(np.einsum('ixyz,ijxyz,jxyz->xyz',q,S,q)))
 pvisc=-2*nu*T1; Hcheck=strain+press+pvisc-Dt
 B=dot(b,b);bgrad=dot(b,k2*b);bstretch=-float(np.mean(np.einsum('ixyz,ijxyz,jxyz->xyz',br,S,br)))
 # coupled heat commutator (b'_t identity,signed)
 T=np.zeros_like(br)
 for j in range(3):T+=cross(grad[:,j],h.inv(1j*k[j]*h.curl(u)))
 bcomm=-2*nu*float(np.mean(np.sum(br*T,axis=0))); Wbprime=bstretch-nu*bgrad+bcomm
 bspec=np.sum(abs(b)**2,axis=0); bout=float(bspec[k2>cut**2].sum()/max(B,1e-300)); pshell={}
 for lo,hi in [(0,2),(2,4),(4,8),(8,16),(16,32),(32,64),(64,128),(128,256)]:pshell[f'Pn_{lo}_{hi}']=float(shells[(k2>=lo**2)&(k2<hi**2)].sum())
 return dict(Rraw=Rraw,Rraw_Z2=Rraw/Z**2,Rraw_ax=geom_ax,Rraw_trans=geom_trans,Rraw_vort=geom_vort,Rraw_pressure=geom_press,E=E,Z=Z,P=P,D=D,H=H,Pprime=Pt,Dprime=Dt,Hprime=Ht,Pprime_N=Pn,Pprime_visc=Pt-Pn,strain=strain,pressure=press,pressure_iso=iso,pressure_dev=press-iso,visc_direct=pvisc,Hprime_check=Hcheck,Hprime_residual=Ht-Hcheck,B=B,bgrad=bgrad,b_stretch=bstretch,b_comm=bcomm,Wbprime=Wbprime,b_out=bout,**pshell)
def run(n,dt,T,gate,out,resume=None):
 g=Grid(n);cut=n//3-1; mask=g.k2<=cut**2;tail=g.k2>=(.8*cut)**2;u=initial(g); t=0.;J=0.;Jr=0.;M=energy(u,g)[1];Z0=M;steps=0;rows=[];reason='target'
 if resume:
  a=np.load(resume); prior=json.loads(Path(resume).with_suffix('.json').read_text()); assert int(a['n'])==n and int(a['cut'])==cut and float(a['nu'])==nu and float(prior['dt'])==dt
  u=a['u']; t=float(a['t']); d=prior['last']; J=d['J']; Jr=d['Jr']; steps=d['steps']; Z0=prior.get('Z0',prior['first']['Z']); M=prior.get('recordM',Z0*np.exp(d['L'])); assert abs(t-d['t'])<1e-14
 def tail_ratio(x):
  spec=np.sum(abs(x)**2,axis=0)*g.k2**2;return float(spec[tail].sum()/max(spec.sum(),1e-300))
 def rhs(x):return mask*(g.nonlinear(x)-nu*g.k2*x)
 def diagrow():
  nonlocal M
  d=diag(u,g,cut);M=max(M,d['Z']);L=np.log(M/Z0);d.update(t=t,J=J,Jr=Jr,L=L,C=Jr/(1+L*L),tail=tail_ratio(u),steps=steps);d['Rraw_fd']=0. if not rows else (d['Rraw']-rows[-1]['Rraw'])/(t-rows[-1]['t']);rows.append(d); Path(out).mkdir(parents=True,exist_ok=True);name=f'N{n}_dt{dt:g}';
  if len(rows)==1 or len(rows)%4==0: np.savez_compressed(Path(out)/(name+f'_snapshot_{steps}.npz'),u=u,t=t,nu=nu,n=n,cut=cut)
  print(n,dt,round(t,8),round(d['H'],5),round(d['Hprime'],4),f'tail={d["tail"]:.2e}',f'RAW={d["Rraw"]:.8g}',f'RAWfd={d["Rraw_fd"]:.8g}',flush=True)
 def jrate(x):
  E,Z,D=energy(x,g);a=g.k2*x;b=g.nonlinear(x);P=dot(a,b);H=P-D;return max(H,0)**2/Z**3,Z
 diagrow();nextobs=(np.floor(t/.001+1e-9)+1)*.001; j0=max(rows[0]['H'],0)**2/rows[0]['Z']**3;lastZ=rows[0]['Z']
 while t<T-1e-15:
  vbound=float(np.sum(np.sqrt(np.sum(abs(u)**2,axis=0))));h=min(dt,T-t,max(nextobs-t,1e-14),.2/(cut*max(vbound,1e-30)));k1=rhs(u);v2=u+.5*h*k1
  if tail_ratio(v2)>gate:reason='stage2 tail';break
  k2=rhs(v2);v3=u+.5*h*k2
  if tail_ratio(v3)>gate:reason='stage3 tail';break
  k3=rhs(v3);v4=u+h*k3
  if tail_ratio(v4)>gate:reason='stage4 tail';break
  k4=rhs(v4);un=u+h/6*(k1+2*k2+2*k3+k4)
  if tail_ratio(un)>gate:reason='endpoint tail';break
  # accurate H at the retained endpoint, computed with same projection; inner product a vanishes outside support
  j1,Z1=jrate(un);dJ=h*(j0+j1)/2;J+=dJ
  if Z1>M:
   # only advancing-record fraction; suppress tiny floating oscillations
   Jr+=dJ*min(1,max(0,(Z1-M)/max(Z1-lastZ,1e-300)));M=Z1
  u=un;t+=h;steps+=1;j0=j1;lastZ=Z1
  if t+1e-12>=nextobs:
   diagrow();nextobs+=.001
  if not np.isfinite(u).all():reason='nonfinite';break
 if abs(rows[-1]['t']-t)>1e-13:diagrow()
 out=Path(out);out.mkdir(parents=True,exist_ok=True);name=f'N{n}_dt{dt:g}'
 with (out/(name+'.csv')).open('w') as f:
  x=csv.DictWriter(f,fieldnames=rows[0]);x.writeheader();x.writerows(rows)
 np.savez_compressed(out/(name+'.npz'),u=u,t=t,nu=nu,n=n,cut=cut)
 summary=dict(n=n,cut=cut,dt=dt,adaptive_CFL_l1_max=.2,target=T,accepted=t,steps=steps,gate=gate,reason=reason,Z0=Z0,recordM=M,resume=resume,first=rows[0],last=rows[-1]);(out/(name+'.json')).write_text(json.dumps(summary,indent=2));print('DONE',n,dt,t,reason,flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--n',type=int,required=True);p.add_argument('--dt',type=float,default=.00005);p.add_argument('--T',type=float,default=.012);p.add_argument('--gate',type=float,default=1e-4);p.add_argument('--out',default='results');p.add_argument('--resume');a=p.parse_args();run(a.n,a.dt,a.T,a.gate,a.out,a.resume)
