# Full native multilevel tensor: material receiver/source, two receiver frequencies, ordered advecting/transported donor pair.
from pathlib import Path
exec(Path('zone_channels.py').read_text().split('c,checkZ,init_share=init_marker(uload(start,0))')[0])
# argv[3] = checkpoint interval in actual half steps; 64 gives 3 checkpoints.
step_stride=int(sys.argv[3])
nb=3; bands=[]
for i in range(3):
 ax=2-i;k=[np.arange(n) if j!=ax else np.arange(1,n) for j in range(3)];z,y,x=np.meshgrid(*k,indexing='ij',sparse=True);r2=z*z+y*y+x*x;bands.append([r2<16,(r2>=16)&(r2<256),r2>=256])
def face_weight(c):return np.stack([.5*(c+shift(c,2-l,-1)) for l in range(3)])
def project_all(F):
 a=trans(F);A=np.zeros((3,n,n,n))
 for i in range(3):A[i][sel[i]]=a[i]
 d=sum(kd[i]*A[i] for i in range(3))/safe
 return [(A[i]-kd[i]*d)[sel[i]] for i in range(3)]
def weighted_grad(U,c):
 out=np.zeros_like(U)
 for l in range(3):
  axl=2-l
  for r in range(3):
   axr=2-r;d=(shift(U[l],axr,-1)-U[l])/dx
   if l==r:mark=shift(c,axl,-1)
   else:mark=.25*(c+shift(c,axl,-1)+shift(c,axr,-1)+shift(shift(c,axl,-1),axr,-1))
   fl=d*mark;sl=[slice(None)]*3;sl[axr]=-1;fl[tuple(sl)]=0;sl=[slice(None)]*3;sl[axl]=-1;fl[tuple(sl)]=0
   prev=np.roll(fl,1,axis=axr);sl=[slice(None)]*3;sl[axr]=0
   if l==r:prev[tuple(sl)]=U[l][tuple(sl)]*c[tuple(sl)]/dx
   else:prev[tuple(sl)]=0
   out[l]+=(prev-fl)/dx
  sl=[slice(None)]*3;sl[axl]=-1;out[l][tuple(sl)]=0
 return out
# Native ordered raw convective flux, advecting p, transported q. Not assumed antisym in enstrophy.
def pair_conv(P,U):
 out=np.zeros_like(U)
 for l in range(3):
  axl=2-l
  for r in range(3):
   axr=2-r;fl=(U[l]+shift(U[l],axr,-1))*(P[r]+shift(P[r],axl,-1))/(4*dx)
   if l!=r:
    sl=[slice(None)]*3;sl[axr]=-1;fl[tuple(sl)]=0;sl=[slice(None)]*3;sl[axl]=-1;fl[tuple(sl)]=0
   prev=np.roll(fl,1,axis=axr);sl=[slice(None)]*3;sl[axr]=0
   if l==r:prev[tuple(sl)]=U[l][tuple(sl)]*P[l][tuple(sl)]/(4*dx)
   else:prev[tuple(sl)]=0
   out[l]-=fl-prev
  sl=[slice(None)]*3;sl[axl]=-1;out[l][tuple(sl)]=0
 return out
mean_dot=lambda a,b:float(np.sum(a*b)/n**3)
def analyze(k,u,c):
 full=trans(u);modes=[[full[i]*bands[i][r] for i in range(3)] for r in range(nb)];ur=[inv(a) for a in modes];Lu=[inv([q*a for q,a in zip(Q,b)]) for b in modes];face=face_weight(c);cd=label_rhs(c,u);faced=face_weight(cd)
 # Riesz test on source output band: W_(i,r,s)=Pi P_s L_chi_i u_r (or Pi P_s chi_face u_r).
 # Complement obtained by exact global test minus A; unused off-diagonal globals vanish by orthogonality.
 testsZ=[];testsE=[];gtests=[];etests=[];Lchi=[];Echi=[]
 for r in range(nb):
  wz=weighted_grad(ur[r],c);we=face*ur[r];Lchi.append(wz);Echi.append(we);z=project_all(wz);e=project_all(we)
  for s in range(nb):
   testsZ.append(inv([z[i]*bands[i][s] for i in range(3)]).ravel());testsE.append(inv([e[i]*bands[i][s] for i in range(3)]).ravel())
   gtests.append(Lu[r].ravel() if r==s else np.zeros(u.size));etests.append(ur[r].ravel() if r==s else np.zeros(u.size))
 WZ=np.stack(testsZ);WE=np.stack(testsE);GZ=np.stack(gtests);GE=np.stack(etests)
 # Z and E tensor layout [receiver region,source region,test band r,output band s,advecting p,transported q].
 CZ=np.zeros((2,2,3,3,3,3));CE=np.zeros_like(CZ);CPZ=np.zeros_like(CZ);CPE=np.zeros_like(CZ);Fsum=np.zeros_like(u);Nsum=np.zeros_like(u)
 for p in range(nb):
  for q in range(nb):
   raw=pair_conv(ur[p],ur[q]);F=inv(project_all(raw));P=F-raw;Fsum+=F;Nsum+=raw
   for j,w in enumerate((face,1-face)):
    f=(w*F).ravel();pr=(w*P).ravel()
    for arr,test,glob,vec in ((CZ,WZ,GZ,f),(CE,WE,GE,f),(CPZ,WZ,GZ,pr),(CPE,WE,GE,pr)):
     a=(test@vec/n**3).reshape(3,3);b=(glob@vec/n**3).reshape(3,3)-a;arr[0,j,:,:,p,q]=a;arr[1,j,:,:,p,q]=b
 # Full local storage and viscous/migration terms include receiver cross r != s, not only diagonal bands.
 SZ=np.zeros((2,3,3));SE=np.zeros_like(SZ);VZ=np.zeros_like(SZ);VE=np.zeros_like(SZ);MZ=np.zeros_like(SZ);ME=np.zeros_like(SZ)
 for r in range(3):
  Ld=weighted_grad(ur[r],cd)
  for s in range(3):
   for i in (0,1):
    ztest=Lchi[r] if i==0 else Lu[r]-Lchi[r];etest=Echi[r] if i==0 else ur[r]-Echi[r]
    SZ[i,r,s]=.5*mean_dot(ztest,ur[s]);SE[i,r,s]=.5*mean_dot(etest,ur[s]);VZ[i,r,s]=-nu*mean_dot(ztest,Lu[s]);VE[i,r,s]=-nu*mean_dot(etest,Lu[s]);MZ[i,r,s]=(1 if i==0 else -1)*.5*mean_dot(Ld,ur[s]);ME[i,r,s]=(1 if i==0 else -1)*.5*mean_dot(faced*ur[r],ur[s])
 # Independent full source at true archived knot using native full RHS.
 Lfull=sum(Lu)
 if k in (start,mid,end):
  G=np.fromfile(f'parcel/g_{N}_{k}.f64','<f8').reshape(3,n,n,n);Ftrue=G+nu*Lfull
 else:
  x,y=masked_conv(u,c);p=pressure_at(k);Ftrue=x+y+np.stack([-(shift(p,2-l,-1)-p)/dx for l in range(3)]);G=Ftrue-nu*Lfull
 checks={'projected_force_rel':float(np.linalg.norm((Fsum-Ftrue).ravel())/max(np.linalg.norm(Ftrue.ravel()),1e-300)), 'global_nonlinear_E':abs(float(CE.sum())), 'global_Z_source':abs(float(CZ.sum())-mean_dot(Lfull,Ftrue)), 'global_E_rate':abs(float(CE.sum()+VE.sum()+ME.sum())-mean_dot(u,G)),'global_Z_rate':abs(float(CZ.sum()+VZ.sum()+MZ.sum())-mean_dot(Lfull,G)), 'global_receiver_cross_Z':float(max(abs(CZ.sum(axis=(0,1,4,5))[r,s]) for r in range(3) for s in range(3) if r!=s)),'global_receiver_cross_E':float(max(abs(CE.sum(axis=(0,1,4,5))[r,s]) for r in range(3) for s in range(3) if r!=s)), 'global_pressure_E':abs(float(CPE.sum())), 'global_pressure_Z':abs(float(CPZ.sum()))}
 # Independent previous high channel matrix on same marker and actual history.
 old=json.load(open(f'channels_{N}_minmod_2.json'));prior=next(x for x in old['rows'] if x['k']==k);high=CZ[:,:,2,2].sum(axis=(2,3));checks['previous_high_channel']=float(np.max(abs(high-np.array(prior['channel']))));highP=CPZ[:,:,2,2].sum(axis=(2,3));checks['previous_pressure_high_channel']=float(np.max(abs(highP-np.array(prior['pressure_channel']))))
 return dict(k=k,t=ts[k],checks=checks,CZ=CZ.tolist(),CE=CE.tolist(),CPZ=CPZ.tolist(),CPE=CPE.tolist(),SZ=SZ.tolist(),SE=SE.tolist(),VZ=VZ.tolist(),VE=VE.tolist(),MZ=MZ.tolist(),ME=ME.tolist(),high_channel=high.tolist(),high_pressure=highP.tolist(),high_receiver_per_donor_pair=CZ[:,:,2,2].tolist(),label_mass=float(c.mean()))
c,checkZ,init_share=init_marker(uload(start,0));mass=float(c.mean());rows=[];masserr=0
for k in range(start,end):
 u0=uload(k,0)
 if (k-start)%step_stride==0  :rows.append(analyze(k,u0,c));print('sample',N,k,rows[-1]['checks'],flush=True)
 dt=ts[k+1]-ts[k];u1=uload(k,1);u2=uload(k,2);c1=c+dt*label_rhs(c,u0);c2=.75*c+.25*(c1+dt*label_rhs(c1,u1));c=(c+2*(c2+dt*label_rhs(c2,u2)))/3;masserr=max(masserr,abs(float(c.mean())-mass))
rows.append(analyze(end,uload(end,0),c));print('sample',N,end,rows[-1]['checks'],flush=True)
res=dict(N=N,method=method,band_edges=[0,4,16,'infinity'],layout=['receiver_region','source_region','test_band_r','output_band_s','advecting_band_p','transported_band_q'],label_mass_error=masserr,label_initial_Z_share=init_share,rows=rows)
Path(f'multilevel_{N}_{method}_{step_stride}.json').write_text(json.dumps(res,separators=(',',':'))+'\n')
