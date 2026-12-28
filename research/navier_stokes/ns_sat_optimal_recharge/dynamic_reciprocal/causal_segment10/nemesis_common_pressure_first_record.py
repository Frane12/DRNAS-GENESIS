import numpy as np, scipy.fft as fft, zipfile,io,hashlib,csv,json,urllib.request,sys,gc
PINS={'N320-primary':'0607aac186e4c5ca20ace438048ebd4ce31320508b5e7c18b55f995fe3578c06','N320-half':'880b7dd0be2a23fc135222a8d24ea85ebbe991f794ea0cc956d83fc7085fa31d','N352-spatial':'74260996bd7ef00491fcb5689001322aee621be390e6e3af6a55bb944eadec05'}
lane=sys.argv[1];PIN=PINS[lane]
URL='https://github.com/Frane12/DRNAS-GENESIS/releases/download/drnas-accepted-first-doubling-52281715495/refined-first-doubling-'+lane+'.zip'
raw=urllib.request.urlopen(URL,timeout=90).read(); assert hashlib.sha256(raw).hexdigest()==PIN;print('ZIP_OK',len(raw),flush=True)
z=zipfile.ZipFile(io.BytesIO(raw)); status=json.loads(z.read('status.json'));summ=json.loads(z.read('summary.json'));hist=list(csv.DictReader(io.StringIO(z.read('history_native.csv').decode())));bysha={r['sha']:r for r in hist}
assert status['status']=='first numerical doubling reached' and summ['all_accepted_sha_verified']
N=status['N'];cut=N//3-1;target=4*cut+2;n=tuple(2*fft.next_fast_len((target+2*d-1)//(2*d)) for d in (3,4,2))
assert all(d*nn>4*cut for d,nn in zip((3,4,2),n))
freq=[3*fft.fftfreq(n[0],1/n[0]),4*fft.fftfreq(n[1],1/n[1]),2*fft.rfftfreq(n[2],1/n[2])]
k=np.meshgrid(*freq,indexing='ij',sparse=True);l=sum(x*x for x in k);li=np.divide(1,l,out=np.zeros_like(l),where=l>0);w=np.full((1,1,n[2]//2+1),2.);w[...,0]=w[...,-1]=1.
def inv(a):return fft.irfftn(a,s=n,axes=(-3,-2,-1),norm='forward',workers=3)
def fr(a):return fft.rfftn(a,axes=(-3,-2,-1),norm='forward',workers=3)
def pressure(a):
 ph=np.zeros(l.shape,complex)
 for i in range(3):
  for j in range(i,3):ph-=(1 if i==j else 2)*k[i]*k[j]*fr(a[i]*a[j])
 return ph*li
def inner(a,b,we=1):return float(np.sum(w*we*np.real(np.sum(np.conj(a)*b,axis=0))))
files=sorted(i for i in z.namelist() if i.startswith('sample_') and i.endswith('.npz'))+['terminal.npz']
def calc(file):
 ar=np.load(io.BytesIO(z.read(file)));uu=ar['u'];t=float(ar['t']);sha=str(ar['sha']);nu=float(ar['nu']);assert hashlib.sha256(np.ascontiguousarray(uu).view(np.uint8)).hexdigest()==sha and sha in bysha and abs(float(bysha[sha]['t'])-t)<1e-12
 idx=ar['k']//np.array([3,4,2]);a=np.zeros((3,*l.shape),complex);a[:,idx[:,0]%n[0],idx[:,1]%n[1],idx[:,2]]=uu
 U=inner(a,a);Z=inner(a,a,l);A=inner(a,a,l*l);M=float(bysha[sha]['record']);z0=1348.250064;U0=100.010016
 h=2*(M/z0)**.25;R=3*(Z/z0)**.25*(U0/U)**.5;S=3*(Z/z0)**.1*(U0/U)**.5;wt=1/(1+np.log(M/z0))
 # Preserve exact origin tie using pinned Z0,U0; h/w based on exact recorded sample record.
 if t==0:R=S=3.
 u=inv(a);s=np.sqrt(np.sum(u*u,axis=0));ph=pressure(u);HH=pressure(inv(a*(l>S*S)))
 G=np.zeros_like(s);B=np.zeros_like(s);adv=np.zeros_like(u);us=np.zeros_like(s)
 for j in range(3):
  du=inv(1j*k[j]*a);ds=np.sum(u*du,axis=0);ds=np.divide(ds,s,out=np.zeros_like(ds),where=s>0)
  G+=np.sum(du*du,axis=0);B+=ds*ds;us+=u[j]*ds;adv-=u[j]*du
 zprime=2*(float(np.mean(np.sum(inv(l*a)*adv,axis=0)))-nu*A)
 e=np.maximum(s-h,0);fac=np.divide(e*e,s,out=np.zeros_like(s),where=s>0);qh=fac*u;qhat=fr(qh);qdiv=fr(np.where(s>h,1-np.divide(h*h,s*s,out=np.zeros_like(s),where=s>0),0)*us)
 dg=sum(-1j*k[j]*np.conj(qhat[j]) for j in range(3))*w
 P=float(np.sum((dg*ph).real));Plo=float(np.sum((dg*ph).real,where=l<=R*R));Phh=float(np.sum((dg*HH).real,where=l>R*R));Pld=float(np.sum((dg*(ph-HH)).real,where=l>R*R))
 Pibp=float(np.sum((np.conj(qdiv)*w*ph).real));D=nu*float(np.mean(fac*(G-B)+2*e*B));Dall=nu*float(np.mean(s*(G+B)));Dfast=nu*float(np.mean(np.where(s>2*h,s*(G+B),0)));Y=float(np.mean(e**3)/3);J=float(np.mean(e**2))
 for j in range(3):adv[j]-=inv(1j*k[j]*ph)
 ah=fr(adv);q=sum(x*y for x,y in zip(k,ah))*li
 for j in range(3):ah[j]-=k[j]*q
 ah[:,l>cut*cut]=0
 ah[:,0,0,0]=0
 natN=inv(ah)
 nuq=-nu*float(np.mean(np.sum(qh*inv(l*a),axis=0)))
 qN=float(np.mean(np.sum(natN*qh,axis=0)));qF=float(np.mean(np.sum(adv*qh,axis=0)))
 corr=qN-qF;rec=(wt*wt*Y+wt*h/4*J);record_rate=rec*max(zprime/Z,0)
 row=dict(t=t,file=file,sha=sha,U=U,Z=Z,M=M,A=A,zprime=zprime,h=h,R=R,S=S,w=wt,P=P,Plo=Plo,Pld=Pld,Phh=Phh,Ppart_def=Plo+Pld+Phh-P,Pibp=Pibp,IBPdef=Pibp-P,D3h=D,D3all=Dall,D3_gt_2h=Dfast,S_h=Y,J_h=J,record_coefficient=rec,conditional_memory_rate=record_rate,GalCorr=corr,full_qN_pressure_def=qF-P,nu_q_D_def=nuq+D,native_fixed_h_S_t=qN+nuq)
 print('ROW',json.dumps(row),flush=True);return row
rows=[calc(f) for f in files];print('DONE',json.dumps(rows),flush=True)
