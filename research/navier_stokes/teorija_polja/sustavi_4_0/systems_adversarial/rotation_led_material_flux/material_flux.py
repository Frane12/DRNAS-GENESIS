"""Replays 9a7a354 state (same source, identical RK4 field stages, same material volume labels).
All tensors raw unnormalized volume integrals of normalized w=omega/epsilon.
A,W nested; B=W-A; C=box-W. Independent B volume sample. Face normals cofactor J.
"""
from pathlib import Path
src=Path('constructed_dns.py').read_text().split('v=initial_field(); p=pts.copy()')[0]
exec(src) # N,dt,eps,power,out from argv; original setup, no evolution
# original A,W labels, then an independent shell volume set
pvol=pts.copy(); na=n; nw=n
h=.05
r=qmc.Sobol(3,scramble=True,seed=20270103).random_base2(power+1)*2-1
r=r[np.max(abs(r),axis=1)>.5][:2**(power-2)]
shell=(centers[:,None,:]+h*r[None,:,:]).reshape(-1,3)
nb=len(shell)
pvol=np.concatenate([pvol,shell]); nv=len(pvol)
V_A=4*(.05)**3; V_W=4*(.10)**3; V_B=V_W-V_A; V_box=(2*np.pi)**3
# every reference face, both quadratures, two nested interfaces, every cube
faces=[]; meta=[]; idx_begin=0; normals=[]; weights=[]
for ri,h in enumerate([.025,.05]):
 for order in [6,10]:
  x,w=np.polynomial.legendre.leggauss(order); xx,yy=np.meshgrid(x,x,indexing='ij')
  ww=np.outer(w,w).ravel()*h*h
  for ci,c in enumerate(centers):
   for j in range(3):
    axes=[(j+1)%3,(j+2)%3]
    for sign in [-1,1]:
     r=np.zeros((order*order,3));r[:,j]=h*sign;r[:,axes[0]]=h*xx.ravel();r[:,axes[1]]=h*yy.ravel()
     faces.append(c+r);m=len(r);normals.extend([j]*m);weights.extend(ww*sign)
     meta.append((ri,order,ci,j,sign,idx_begin,idx_begin+m));idx_begin+=m
pf=np.concatenate(faces); weights=np.asarray(weights); normals=np.asarray(normals)
p=np.concatenate([pvol,pf]); J=np.repeat(np.eye(3)[None],len(pf),axis=0)
# J'=physical grad U along the actual face label at the same RK4 stage
def stage(v,p,J):
 k1,u=rhs(v); adv=sample(u,p)
 A=eps*sample(grad(v),p[nv:]); dJ=np.einsum('nij,njk->nik',A,J)
 return k1,adv,dJ
def step_all(v,p,J,h):
 k1,l1,j1=stage(v,p,J)
 k2,l2,j2=stage(v+h*k1/2,p+h*l1/2,J+h*j1/2)
 k3,l3,j3=stage(v+h*k2/2,p+h*l2/2,J+h*j2/2)
 k4,l4,j4=stage(v+h*k3,p+h*l3,J+h*j3)
 return v+h*(k1+2*k2+2*k3+k4)/6,p+h*(l1+2*l2+2*l3+l4)/6,J+h*(j1+2*j2+2*j3+j4)/6
def md(a,b,weights):
 return (np.einsum('n,ni,nj->ij',weights,a,b)+np.einsum('n,ni,nj->ij',weights,b,a))/2
def measure(v,p,J,t):
 wh=curl(v); wg=ift(wh); gwg=grad(wh); dωg=ift(-nu*k2*wh)
 w=sample(wg,p);gw=sample(gwg,p);dw=sample(dωg,p[:nv])
 Av=eps*sample(grad(v),p[:nv]);stretch=matvec(Av,w[:nv])
 rows=[]
 for sl,V in [(slice(0,na),V_A),(slice(na,na+nw),V_W),(slice(na+nw,nv),V_B)]:
  wgt=np.full(sl.stop-sl.start,V/(sl.stop-sl.start))
  G=md(w[sl],w[sl],wgt)/2;D=md(w[sl],dw[sl],wgt)
  L=nu*np.einsum('n,nik,njk->ij',wgt,gw[sl],gw[sl]);S=md(w[sl],stretch[sl],wgt)
  rows.append(dict(G=G.tolist(),D=D.tolist(),L=L.tolist(),S=S.tolist(),Finferred=(D+L).tolist()))
 # Exact surface normal in reference quadrature via oriented cofactor columns
 ncof=np.stack([np.cross(J[:,:, (j+1)%3],J[:,:, (j+2)%3]) for j in range(3)],axis=2)
 Nvec=ncof[np.arange(len(pf)),:,normals]
 # independent cofactor = det J J^-T; compare.
 det=np.linalg.det(J); Nc2=(det[:,None,None]*np.linalg.inv(J).transpose(0,2,1))[np.arange(len(pf)),:,normals]
 ngrad=matvec(gw[nv:],Nvec)
 allF={}; details={}
 for ri in range(2):
  for order in [6,10]:
   f=np.zeros((3,3));fs=[]
   for r,o,c,j,s,a,b in meta:
    if (r,o)!=(ri,order):continue
    ff=nu*md(w[nv+a:nv+b],ngrad[a:b],weights[a:b]);f+=ff
    fs.append(dict(cube=c,axis=j,sign=s,F=ff.tolist()))
   key=f'{ri}_{order}';allF[key]=f.tolist();details[key]=fs
 # whole-box viscous matrix: independent grid volume integration (periodic integration by parts).
 Lbox=nu*V_box/(N**3)*np.einsum('ikxyz,jkxyz->ij',gwg,gwg)
 Gbox=V_box/(2*N**3)*np.einsum('ixyz,jxyz->ij',wg,wg)
 Dbox=V_box/(2*N**3)*(np.einsum('ixyz,jxyz->ij',wg,dωg)+np.einsum('jxyz,ixyz->ij',wg,dωg))
 # Whole-box nonlinear enstrophy stretching (no claim about projection; measure actual physical)
 return dict(t=t,rows=rows,F=allF,faces=details,det_error=float(np.max(abs(det-1))),cofactor_error=float(np.max(abs(Nvec-Nc2))),box=dict(L=Lbox.tolist(),D=Dbox.tolist(),G=Gbox.tolist(),visc_closure=float(np.max(abs(Dbox+Lbox)))))
v=initial_field()
data=dict(N=N,dt=dt,power=power,eps=eps,nu=nu,volumes=[V_A,V_B,V_box-V_W],nested_volume=V_W,archive='9a7a354',times=[])
# preserve original Q, compare original volume diagnostics from same history.
fname=f'construct_{N}_{str(dt).lstrip("0")}_{str(eps).lstrip("0")}_{power}.json'
# archive filenames store '.02' etc
archive=json.load(open(fname)) if os.path.exists(fname) else None
if archive is not None:data['Q']=[x['Q'] for x in archive['initial']['rows']]
else:
 initial=diag(v,pvol[:2*n],True);data['Q']=[np.linalg.eigh(np.array(x['B']))[1][:,:2].tolist() for x in initial['rows']]
def record(t):
 row=measure(v,p,J,t)
 if archive is not None:
  old=min(archive['times'],key=lambda x:abs(x['t']-t))
  if abs(old['t']-t)<1e-8:
   row['replay_G_error']=max(float(np.max(abs(np.array(row['rows'][k]['G'])/[V_A,V_W][k]-np.array(old['rows'][k]['G'])))) for k in range(2))
   row['replay_D_error']=max(float(np.max(abs(np.array(row['rows'][k]['D'])/[V_A,V_W][k]-(np.array(old['rows'][k]['Iv'])+np.array(old['rows'][k]['Ov']))))) for k in range(2))
 data['times'].append(row)
 tmp=out+'.tmp';open(tmp,'w').write(json.dumps(data));os.replace(tmp,out)
record(0)
for j in range(1,round(H/dt)+1):
 v,p,J=step_all(v,p,J,dt)
 if j%max(1,round(.02/dt))==0:
  t=j*dt;record(t)
  if j%max(1,round(.2/dt))==0:
   a=data['times'][-1]; print(N,dt,t,'F_A',np.trace(a['F']['0_10'])/V_A,'D_A',np.trace(a['rows'][0]['D'])/V_A,'det',a['det_error'],flush=True)
print('COMPLETE',N,dt,power,flush=True)
