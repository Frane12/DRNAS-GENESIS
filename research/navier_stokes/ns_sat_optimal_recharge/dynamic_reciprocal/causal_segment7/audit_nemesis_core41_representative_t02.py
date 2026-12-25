import numpy as np,zipfile,json,sys,math,hashlib
from fractions import Fraction
from concurrent.futures import ProcessPoolExecutor,as_completed
from scipy import fft
import types
solver=types.ModuleType("nemesis_solver")
exec("import numpy as np, scipy.fft as fft, sys, json, csv, argparse, time\nfrom pathlib import Path\nnu=1e-8\nAX=(-3,-2,-1)\ndef cross(a,b):\n return np.stack((a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]))\nclass Grid:\n def __init__(self,n,workers=2):\n  self.n=n; self.workers=workers\n  f=np.rint(fft.fftfreq(n)*n).astype(float); self.f=f\n  self.k=np.array(np.meshgrid(f,f,f,indexing='ij')); self.k2=np.sum(self.k*self.k,axis=0); self.ki=np.divide(1,self.k2,out=np.zeros_like(self.k2),where=self.k2>0)\n def fwd(self,v): return fft.fftn(v,axes=AX,norm='forward',workers=self.workers)\n def inv(self,v): return fft.ifftn(v,axes=AX,norm='forward',workers=self.workers).real\n def curl(self,v): return 1j*cross(self.k,v)\n def project(self,v): return v-self.k*(np.sum(self.k*v,axis=0)*self.ki)\n def nonlinear(self,u): return self.project(self.fwd(cross(self.inv(u),self.inv(self.curl(u)))))\ndef initial(g):\n u=np.zeros((3,g.n,g.n,g.n),complex)\n for k,v in [((3,0,0),[0,-3j,3]),((0,4,0),[-4j,0,4]),((3,4,0),[-.04j,.03j,-.05]),((0,0,2),[.002,.002j,0])]:\n  u[(slice(None),)+tuple(x%g.n for x in k)]=v;u[(slice(None),)+tuple(-x%g.n for x in k)]=np.conj(v)\n return u\ndef dot(a,b): return float(np.vdot(a,b).real)\ndef embed(u,g,h):\n out=np.zeros((3,h.n,h.n,h.n),complex); f=g.f.astype(int)%h.n\n out[np.ix_(np.arange(3),f,f,f)]=u;return out\ndef energy(u,g):\n spec=np.sum(abs(u)**2,axis=0);return .5*float(spec.sum()),float((g.k2*spec).sum()),nu*float((g.k2**2*spec).sum())\ndef diag(u,g,cut):\n h=Grid(fft.next_fast_len(4*cut+2),g.workers);u=embed(u,g,h);k=h.k;k2=h.k2\n a=k2*u;v=h.inv(u);om=h.inv(h.curl(u));ar=h.inv(a);b=h.nonlinear(u);br=h.inv(b);w=b-nu*a;wr=h.inv(w)\n E,Z,D=energy(u,h);P=dot(a,b);H=P-D\n # exact all-output continuum tangent of polynomial field: no retained-mode mask\n adj=h.fwd(cross(om,ar))+h.curl(h.fwd(cross(ar,v)))\n shells=np.sum((np.conj(b)*(k2*b+adj)).real,axis=0)\n Pn=float(shells.sum());Pt=dot(k2*w,b)+float(np.mean(np.sum(ar*(cross(wr,om)+cross(v,h.inv(h.curl(w)))),axis=0)))\n Dt=2*nu*dot(a,k2*w);Ht=Pt-Dt\n # independently reconstruct strain and pressure Hessian\n grad=np.stack([h.inv(1j*k[j]*u) for j in range(3)],axis=1) # i,j\n S=.5*(grad+grad.swapaxes(0,1));So=np.einsum('ijxyz,jxyz->ixyz',S,om)\n strain=float(np.mean(np.sum(So**2,axis=0)));pressure_source=np.einsum('ijxyz,jixyz->xyz',grad,grad);ph=h.fwd(pressure_source)*h.ki\n press=0.;iso=0.\n for i in range(3):\n  for j in range(3):\n   hp=h.inv(-k[i]*k[j]*ph);press-=float(np.mean(om[i]*om[j]*hp))\n iso=float(np.mean(np.sum(om**2,axis=0)*pressure_source/3))\n T1=0.\n for j in range(3):\n  q=h.inv(1j*k[j]*h.curl(u));T1+=float(np.mean(np.einsum('ixyz,ijxyz,jxyz->xyz',q,S,q)))\n pvisc=-2*nu*T1; Hcheck=strain+press+pvisc-Dt\n B=dot(b,b);bgrad=dot(b,k2*b);bstretch=-float(np.mean(np.einsum('ixyz,ijxyz,jxyz->xyz',br,S,br)))\n # coupled heat commutator (b'_t identity,signed)\n T=np.zeros_like(br)\n for j in range(3):T+=cross(grad[:,j],h.inv(1j*k[j]*h.curl(u)))\n bcomm=-2*nu*float(np.mean(np.sum(br*T,axis=0))); Wbprime=bstretch-nu*bgrad+bcomm\n bspec=np.sum(abs(b)**2,axis=0); bout=float(bspec[k2>cut**2].sum()/max(B,1e-300)); pshell={}\n for lo,hi in [(0,2),(2,4),(4,8),(8,16),(16,32),(32,64),(64,128),(128,256)]:pshell[f'Pn_{lo}_{hi}']=float(shells[(k2>=lo**2)&(k2<hi**2)].sum())\n return dict(E=E,Z=Z,P=P,D=D,H=H,Pprime=Pt,Dprime=Dt,Hprime=Ht,Pprime_N=Pn,Pprime_visc=Pt-Pn,strain=strain,pressure=press,pressure_iso=iso,pressure_dev=press-iso,visc_direct=pvisc,Hprime_check=Hcheck,Hprime_residual=Ht-Hcheck,B=B,bgrad=bgrad,b_stretch=bstretch,b_comm=bcomm,Wbprime=Wbprime,b_out=bout,**pshell)\ndef run(n,dt,T,gate,out,resume=None):\n g=Grid(n);cut=n//3-1; mask=g.k2<=cut**2;tail=g.k2>=(.8*cut)**2;u=initial(g); t=0.;J=0.;Jr=0.;M=energy(u,g)[1];Z0=M;steps=0;rows=[];reason='target'\n if resume:\n  a=np.load(resume); prior=json.loads(Path(resume).with_suffix('.json').read_text()); assert int(a['n'])==n and int(a['cut'])==cut and float(a['nu'])==nu and float(prior['dt'])==dt\n  u=a['u']; t=float(a['t']); d=prior['last']; J=d['J']; Jr=d['Jr']; steps=d['steps']; Z0=prior.get('Z0',prior['first']['Z']); M=prior.get('recordM',Z0*np.exp(d['L'])); assert abs(t-d['t'])<1e-14\n def tail_ratio(x):\n  spec=np.sum(abs(x)**2,axis=0)*g.k2**2;return float(spec[tail].sum()/max(spec.sum(),1e-300))\n def rhs(x):return mask*(g.nonlinear(x)-nu*g.k2*x)\n def diagrow():\n  nonlocal M\n  d=diag(u,g,cut);M=max(M,d['Z']);L=np.log(M/Z0);d.update(t=t,J=J,Jr=Jr,L=L,C=Jr/(1+L*L),tail=tail_ratio(u),steps=steps);rows.append(d);print(n,dt,round(t,8),round(d['H'],5),round(d['Hprime'],4),f'tail={d[\"tail\"]:.2e}',flush=True)\n def jrate(x):\n  E,Z,D=energy(x,g);a=g.k2*x;b=g.nonlinear(x);P=dot(a,b);H=P-D;return max(H,0)**2/Z**3,Z\n diagrow();nextobs=(np.floor(t/.001+1e-9)+1)*.001; j0=max(rows[0]['H'],0)**2/rows[0]['Z']**3;lastZ=rows[0]['Z']\n while t<T-1e-15:\n  h=min(dt,T-t);k1=rhs(u);v2=u+.5*h*k1\n  if tail_ratio(v2)>gate:reason='stage2 tail';break\n  k2=rhs(v2);v3=u+.5*h*k2\n  if tail_ratio(v3)>gate:reason='stage3 tail';break\n  k3=rhs(v3);v4=u+h*k3\n  if tail_ratio(v4)>gate:reason='stage4 tail';break\n  k4=rhs(v4);un=u+h/6*(k1+2*k2+2*k3+k4)\n  if tail_ratio(un)>gate:reason='endpoint tail';break\n  # accurate H at the retained endpoint, computed with same projection; inner product a vanishes outside support\n  j1,Z1=jrate(un);dJ=h*(j0+j1)/2;J+=dJ\n  if Z1>M:\n   # only advancing-record fraction; suppress tiny floating oscillations\n   Jr+=dJ*min(1,max(0,(Z1-M)/max(Z1-lastZ,1e-300)));M=Z1\n  u=un;t+=h;steps+=1;j0=j1;lastZ=Z1\n  if t+1e-12>=nextobs:\n   diagrow();nextobs+=.001\n  if not np.isfinite(u).all():reason='nonfinite';break\n if abs(rows[-1]['t']-t)>1e-13:diagrow()\n out=Path(out);out.mkdir(parents=True,exist_ok=True);name=f'N{n}_dt{dt:g}'\n with (out/(name+'.csv')).open('w') as f:\n  x=csv.DictWriter(f,fieldnames=rows[0]);x.writeheader();x.writerows(rows)\n np.savez_compressed(out/(name+'.npz'),u=u,t=t,nu=nu,n=n,cut=cut)\n summary=dict(n=n,cut=cut,dt=dt,target=T,accepted=t,steps=steps,gate=gate,reason=reason,Z0=Z0,recordM=M,resume=resume,first=rows[0],last=rows[-1]);(out/(name+'.json')).write_text(json.dumps(summary,indent=2));print('DONE',n,dt,t,reason,flush=True)\nif __name__=='__main__':\n p=argparse.ArgumentParser();p.add_argument('--n',type=int,required=True);p.add_argument('--dt',type=float,default=.00005);p.add_argument('--T',type=float,default=.012);p.add_argument('--gate',type=float,default=1e-4);p.add_argument('--out',default='results');p.add_argument('--resume');a=p.parse_args();run(a.n,a.dt,a.T,a.gate,a.out,a.resume)\n",solver.__dict__)
PANEL_FILE="github-actions-artifact-17851700299.zip"
z=zipfile.ZipFile(PANEL_FILE)
assert hashlib.sha256(open(PANEL_FILE,'rb').read()).hexdigest()=="9ae4d1755f9d9c842bd5c79f463b1feff35245bb722d1b6402109910d7202957"
catalog=json.loads(z.read("rational_catalog.json"));rows=[(i,r) for i,r in enumerate(catalog) if all(r[x] for x in ('rank3','compression','both_above_cap','both_speeds_decline','ex_material_grows'))];groups={}
for i,r in rows: groups.setdefault((tuple(r["abc"]),float(Fraction(r["nu"]))),[]).append((i,float(Fraction(r["W"])),r))
assert len(rows)==41 and len(groups)==21
def initial(g,abc):
 b,c,e,f=abc;u=np.zeros((3,g.n,g.n,g.n),complex)
 for ax,B,C in [(1,b,c),(2,e,f)]:
  for m,A in [(0,2.),(1,(B-1j*C)/2),(-1,(B+1j*C)/2)]:
   for s in (-1,1):
    k=[m,0,0];k[ax]=s;v=np.zeros(3,complex);v[0]=A/2;v[ax]=-m*s*A/2;u[(slice(None),)+tuple(x%g.n for x in k)]+=v
 return u
def axis_eval(f,g,x):
 return (np.sum(f,axis=(-1,-2))@np.exp(1j*g.f*x)).real
def axial_vel(u,g,x):return float(axis_eval(u,g,x)[0])
def xyz_eval(f,g,x):
 return axis_eval(f,g,x)
def coeff(r,W,m):
 if m=="full": return r,1.,0.
 c=W*r/(W+r);cp=W*W/(W+r)**2;cpp=-2*W*W/(W+r)**3
 return (c,cp,cpp) if m=="cap" else (r-c,1-cp,-cpp)
def dh(n,r,m,mp):return m*np.eye(3)+r*mp*np.outer(n,n)
def d2(n,r,mp,mpp,v):
 a=n@v;return 2*mp*a*v+(r*mpp*a*a+mp*(v@v-a*a))*n
def component(U,V,du,dv,gpU,gpV,lapU,lapV,agU,agV,nu,W,mode,rho):
 r=np.linalg.norm(U);s=np.linalg.norm(V);nU=U/r;nV=V/s;d=U-V;q=d[0];K=np.diag([3.25,.25,.25])/rho**3;kd=K@d
 m,mp,mpp=coeff(r,W,mode);n,np1,npp=coeff(s,W,mode);A=dh(nU,r,m,mp);B=dh(nV,s,n,np1);h=m*U-n*V;J=h@d;JK=h@kd
 def force(a,b):return (A@a-B@b)@kd+h@K@(a-b)
 P=force(-gpU,-gpV);Vforce=nu*force(lapU,lapV)
 # axial material pair geometry. Retain the full turning formula even though reflected tranverse velocity ~0.
 dp=d.copy();dp[0]=0;Gkern=-3*q/rho*JK+3/rho**4*(q*h@dp+h[0]*(dp@dp))
 C=-3*1.25*q*J/rho**4
 curv=0.;loss=0.;square=0.;direct=0.
 S=(K@((A+B)/2)+((A+B)/2)@K)/2;Cmat=A-B
 for i in range(3):
  a=du[:,i];b=dv[:,i];D=a-b;m0=(a+b)/2;b0=K@Cmat@m0;inv=np.linalg.solve(S,b0)
  gamma=(d2(nU,r,mp,mpp,a)-d2(nV,s,np1,npp,b))@kd;l=.5*b0@inv;z=D+inv/2
  curv+=gamma; loss+=l; square+=2*z@S@z;direct+=2*D@K@(A@a-B@b)+gamma
 Mvis=-nu*(curv-loss);Qvis=nu*square; R=P+C+Mvis
 aa=-gpU+nu*lapU;bb=-gpV+nu*lapV
 unweighted_rate=(A@aa-B@bb)@d+h@(aa-bb)
 return dict(stock=JK,J=J,P=P,Vforce=Vforce,Gkern=Gkern,mat_rate=P+Vforce+Gkern,mat_rate_galerkin=force(agU,agV)+Gkern,C=C,Mvis=Mvis,Qvis=Qvis,loss=nu*loss,R=R,net=R-Qvis,unweighted_rate=unweighted_rate,square_error=abs(direct-(square+curv-loss))/(1+abs(direct)))
def diag(u,g,h,x,nu,group,t,rhs,lossE,initialE,tail,tailmx,record):
 pad=solver.embed(u,g,h);grad=[h.inv(1j*h.k[i]*pad) for i in range(3)]
 tr=sum(grad[i][j]*grad[j][i] for i in range(3) for j in range(3));p=h.fwd(tr)*h.ki;pg=1j*h.k*p
 vel=[xyz_eval(u,g,xj) for xj in x];du=[np.column_stack([xyz_eval(1j*g.k[i]*u,g,xj) for i in range(3)]) for xj in x]
 gpv=[xyz_eval(pg,h,xj) for xj in x];lap=[xyz_eval(-g.k2*u,g,xj) for xj in x]
 rt=rhs(u);ag=[xyz_eval(rt,g,xj)+du[j]@vel[j] for j,xj in enumerate(x)]
 a=[-gpv[j]+nu*lap[j] for j in range(2)];r=[np.linalg.norm(v) for v in vel];dr=[vel[j]@a[j]/r[j] for j in range(2)]
 rho=x[0]-x[1];assert rho>0
 spec=np.sum(abs(u)**2,axis=0);E=.5*spec.sum();Z=(g.k2*spec).sum();D=nu*(g.k2*g.k2*spec).sum();N=g.nonlinear(u);P=np.vdot(g.k2*u,N).real;H=P-D
 result=dict(t=t,x=x.tolist(),rho=rho,speed=r,dspeed=dr,q=float(vel[0][0]-vel[1][0]),E=float(E),Z=float(Z),H=float(H),tail=tail(u),tailmax=tailmx,energy_error=float(E-initialE+lossE),material_accel_err=float(max(np.max(abs(a[j]-ag[j])) for j in range(2))),axial_symmetry_residual=float(max(np.max(abs(v[1:])) for v in vel)),caps={})
 for id,W,ref in group:
  comps={m:component(vel[0],vel[1],du[0],du[1],gpv[0],gpv[1],lap[0],lap[1],ag[0],ag[1],nu,W,m,rho) for m in ['full','cap','ex']}
  ex=comps['ex'];full=comps['full'];cap=comps['cap']
  split=max(abs(cap[k]+ex[k]-full[k]) for k in ('stock','mat_rate','mat_rate_galerkin','P','Vforce','Gkern','net'))
  cross=(cap['loss']+ex['loss']-full['loss'])-(cap['Qvis']+ex['Qvis']-full['Qvis'])
  predicate=result["q"]<0 and max(dr)<0 and min(r)>W and ex["mat_rate"]>0
  if t==0:
   assert max(abs(r[0]-float(Fraction(ref["R"]))),abs(r[1]-float(Fraction(ref["S"]))),abs(gpv[0][0]-float(Fraction(ref["pU"]))),abs(gpv[1][0]-float(Fraction(ref["pV"]))),abs(dr[0]-float(Fraction(ref["du"]))),abs(dr[1]-float(Fraction(ref["dv"]))))<1e-9,(id,ref,r,dr,gpv)
   assert abs(ex['stock']*rho**3-float(Fraction(ref['ex']['stock'])))<1e-9
   assert abs(ex['P']*rho**3-float(Fraction(ref['ex']['P'])))<1e-9
   assert abs(ex['Mvis']*rho**3-float(Fraction(ref['ex']['Vrem'])))<1e-9
   assert predicate
  result['caps'][str(id)]=dict(W=W,ex=ex,cap_net=cap['net'],full_net=full['net'],split_error=split,cross_error=cross,predicate=bool(predicate))
 return result
ANCHORS=json.loads("[{\"abc\":[1,-1,1,-1],\"nu\":0.1,\"ids\":[480],\"lanes\":[{\"n\":24,\"dt\":0.0005,\"field_sha256\":\"941d0365a9d6367df65cc19a86a4a8af1b960a055f38f9550e9b7dc673a992a8\",\"rho\":1.4159406410745214},{\"n\":24,\"dt\":0.00025,\"field_sha256\":\"b6a5efcf08c36b7c5a9f5a2a1942d30ff017f198f8ed50b851604fea23e2968c\",\"rho\":1.4159406410744775},{\"n\":32,\"dt\":0.0005,\"field_sha256\":\"b75fbb73f4c3663f133ce2ab94031452da202a11d6e4283d6dd48d089f47932d\",\"rho\":1.4159406411911972}]},{\"abc\":[1,-1,1,1],\"nu\":0.1,\"ids\":[496,497],\"lanes\":[{\"n\":24,\"dt\":0.0005,\"field_sha256\":\"926106e283dd328e1fada8625a3bac32d8c5fe0265ea01cd80c83b92249c12c7\",\"rho\":1.48875798945314},{\"n\":24,\"dt\":0.00025,\"field_sha256\":\"232caaf823448b0ee8112c5b3328ea67c99e19c5b91c503ee8c254ffc549bf66\",\"rho\":1.488757989453038},{\"n\":32,\"dt\":0.0005,\"field_sha256\":\"5127c8b4e4a89fd1ddde5d2cbb976e86f94721775f7d149716663cc4109c735b\",\"rho\":1.4887579895251628}]}]")
def lane(abc,nu,group,n,dt,T=.2):
 anchor=next(l for g in ANCHORS if tuple(g['abc'])==tuple(abc) and g['nu']==nu for l in g['lanes'] if l['n']==n and l['dt']==dt)
 anchor_ok=False
 g=solver.Grid(n,workers=1);cut=n//3-1;mask=g.k2<=cut**2;tailmask=g.k2>=(.8*cut)**2
 h=solver.Grid(fft.next_fast_len(4*cut+2),workers=1)
 u=initial(g,abc);assert np.max(abs(u*(~mask)))==0
 x=np.array([np.pi/2,0.]);rhs=lambda u:mask*(g.nonlinear(u)-nu*g.k2*u)
 vel=lambda u,x:np.array([axial_vel(u,g,xj) for xj in x])
 def tail(u):
  a=np.sum(abs(u)**2,axis=0)*g.k2**2;return float(np.sum(a[tailmask])/max(np.sum(a),1e-300))
 initialE=.5*np.sum(abs(u)**2);lossE=0.;t=0.;maxTail=tail(u);reason='target';rows=[];everyn=int(round(.002/dt));total=int(round(T/dt))
 rows.append(diag(u,g,h,x,nu,group,t,rhs,lossE,initialE,tail,maxTail,0))
 for i in range(1,total+1):
  if dt*cut*float(np.sum(np.sqrt(np.sum(abs(u)**2,axis=0))))>.2:reason='CFL';break
  k1=rhs(u);l1=vel(u,x);v2=u+dt*k1/2;x2=x+dt*l1/2
  t2=tail(v2)
  if t2>1e-4 or not np.isfinite(v2).all():reason='stage2 tail';break
  k2=rhs(v2);l2=vel(v2,x2);v3=u+dt*k2/2;x3=x+dt*l2/2
  t3=tail(v3)
  if t3>1e-4 or not np.isfinite(v3).all():reason='stage3 tail';break
  k3=rhs(v3);l3=vel(v3,x3);v4=u+dt*k3;x4=x+dt*l3
  t4=tail(v4)
  if t4>1e-4 or not np.isfinite(v4).all():reason='stage4 tail';break
  k4=rhs(v4);l4=vel(v4,x4);un=u+dt*(k1+2*k2+2*k3+k4)/6;xn=x+dt*(l1+2*l2+2*l3+l4)/6;tn=tail(un)
  if tn>1e-4 or not np.isfinite(un).all():reason='endpoint tail';break
  lossE+=nu*dt*sum(w*np.sum(g.k2*np.sum(abs(v)**2,axis=0)) for w,v in zip([1,2,2,1],[u,v2,v3,v4]))/6
  u=un;x=xn;t=i*dt;maxTail=max(maxTail,t2,t3,t4,tn)
  if i==round(.04/dt):
   assert hashlib.sha256(u.tobytes()).hexdigest()==anchor['field_sha256'] and abs((x[0]-x[1])-anchor['rho'])<1e-14
   anchor_ok=True
  if i%everyn==0 or i==total:rows.append(diag(u,g,h,x,nu,group,t,rhs,lossE,initialE,tail,maxTail,0))
 if rows[-1]['t']<t:rows.append(diag(u,g,h,x,nu,group,t,rhs,lossE,initialE,tail,maxTail,0))
 return dict(anchor_ok=anchor_ok,n=n,cut=cut,dt=dt,t=t,reason=reason,maxTail=maxTail,field_sha256=hashlib.sha256(u.tobytes()).hexdigest(),rows=rows)
def run(keygroup):
 (abc,nu),group=keygroup
 # Base, dt/2, spatial comparison. No time extrapolation beyond strict tails.
 out=dict(abc=abc,nu=nu,ids=[i for i,*_ in group],lanes=[lane(abc,nu,group,*spec) for spec in [(24,.0005),(24,.00025),(32,.0005)]])
 return out
def summarize(g):
 def lan(l):
  rows=l['rows'];o={k:l[k] for k in ('anchor_ok','n','cut','dt','t','reason','maxTail','field_sha256')};o['nobs']=len(rows)
  o['max_energy_error']=max(abs(r['energy_error']) for r in rows);o['max_galerkin_accel_error']=max(r['material_accel_err'] for r in rows);o['max_symmetry']=max(r['axial_symmetry_residual'] for r in rows)
  o['max_split']=max(c['split_error'] for r in rows for c in r['caps'].values());o['max_cross']=max(abs(c['cross_error']) for r in rows for c in r['caps'].values());o['max_square_error']=max(c['ex']['square_error'] for r in rows for c in r['caps'].values())
  o['pair_initial']=dict(t=rows[0]['t'],speeds=rows[0]['speed'],speed_rate=rows[0]['dspeed'],rho=rows[0]['rho'],q=rows[0]['q']);o['pair_final']=dict(t=rows[-1]['t'],speeds=rows[-1]['speed'],speed_rate=rows[-1]['dspeed'],rho=rows[-1]['rho'],q=rows[-1]['q'])
  o['cap_rows']={}
  for id in rows[0]['caps']:
   c=[(r,r['caps'][id]) for r in rows];xx=[x['ex'] for _,x in c];W=c[0][1]['W']
   integ={k:float(np.trapezoid([y[k] for y in xx],[r['t'] for r,_ in c])) for k in ('P','Vforce','Gkern','mat_rate','Mvis','Qvis','C','R','net')}
   o['cap_rows'][id]=dict(W=W,initial=xx[0],final=xx[-1],material_integrals=integ,stock_delta=xx[-1]['stock']-xx[0]['stock'],trap_error=integ['mat_rate']-(xx[-1]['stock']-xx[0]['stock']),predicate_all=all(x['predicate'] for _,x in c),predicate_count=sum(x['predicate'] for _,x in c),first_fail=next((r['t'] for r,x in c if not x['predicate']),None),first_fail_reason=next((dict(q=r['q'],speed=r['speed'],dspeed=r['dspeed'],mat_rate=x['ex']['mat_rate']) for r,x in c if not x['predicate']),None),min_mat_rate=min(y['mat_rate'] for y in xx),max_mat_rate=max(y['mat_rate'] for y in xx),growth_samples=sum(y['mat_rate']>0 for y in xx),both_decline_samples=sum(max(r['dspeed'])<0 for r,x in c),compression_samples=sum(r['q']<0 for r,x in c),both_above_samples=sum(min(r['speed'])>W for r,x in c),max_mat_galerkin_gap=max(abs(y['mat_rate_galerkin']-y['mat_rate']) for y in xx))
  # record compact trace at every measured time for spatial lane only.
  if l['n']==32:
   o['trace_cols']=['t','rho','U','V','dU','dV','H','E','Z','tail','ex_stock','ex_J','ex_mat_rate','ex_unweighted_rate','P','Vforce','Gkern','Mvis','Qvis','C','net','predicate']
   o['trace']={id:[[r['t'],r['rho'],*r['speed'],*r['dspeed'],r['H'],r['E'],r['Z'],r['tail'],*[r['caps'][id]['ex'][k] for k in ('stock','J','mat_rate','unweighted_rate','P','Vforce','Gkern','Mvis','Qvis','C','net')],int(r['caps'][id]['predicate'])] for r in rows] for id in rows[0]['caps']}
  return o
 base=g['lanes'][0];comp=[]
 for other in g['lanes'][1:]:
  a={round(r['t'],10):r for r in base['rows']};b={round(r['t'],10):r for r in other['rows']};ts=sorted(set(a)&set(b));err={}
  for k in ('stock','J','P','Vforce','Mvis','Qvis','C','Gkern','mat_rate','net'):
   err[k]=max(abs(a[t]['caps'][id]['ex'][k]-b[t]['caps'][id]['ex'][k])/(1+abs(b[t]['caps'][id]['ex'][k])) for t in ts for id in a[t]['caps'])
  comp.append(dict(n=other['n'],dt=other['dt'],ncommon=len(ts),max_scaled_errors=err,position_error=max(np.max(abs(np.array(a[t]['x'])-b[t]['x'])) for t in ts)))
 return dict(abc=g['abc'],nu=g['nu'],ids=g['ids'],lanes=[lan(l) for l in g['lanes']],comparisons=comp)
if __name__=="__main__":
 with ProcessPoolExecutor(max_workers=2) as pool:
  fs=[pool.submit(run,g) for g in groups.items() if any(tuple(a['abc'])==g[0][0] and a['nu']==g[0][1] for a in ANCHORS)]
  for f in as_completed(fs): print(json.dumps(summarize(f.result()),separators=(',',':'),default=lambda x:x.item()),flush=True)
