"""Padded donor product, independent material donor rate and exact endpoint split.
Source-labelled Biot-Savart strain, not independent NS evolutions.
Usage: python donor.py k64.json result.json
"""
import numpy as np,json,sys,time
from pathlib import Path
from scipy.integrate import simpson
from scipy.signal import resample
from scipy import fft
src=Path(sys.argv[1]);out=Path(sys.argv[2]);d=json.load(open(src));N=d['N'];dt=d['dt'];root=Path(__file__).resolve().parent
argv=sys.argv;sys.argv=['k5_history.py',str(N),str(dt),'/tmp/no_history_output.json']
prefix=(root/'k5_history.py').read_text().split('q,S=makeq(u);old=')[0]
ns={'__file__':str(root/'k5_history.py')};exec(compile(prefix,'k5_history.py','exec'),ns);sys.argv=argv
globals().update({k:ns[k] for k in ['u','m','points','lab','weights','nu','k','k2','shape','ip','grad','real','hat','curl','project','ustate','makeq','zval','advect_mask','inv','center','x','y','z']})
# Original soft masks and independent tighter/looser family.
r=sum(1-np.cos(a-b) for a,b in zip([x,y,z],center))
def mask_family(scale):
 a=.8*np.exp(-r/(.17*scale));b=.8*np.exp(-r/(.72*scale));return np.array([a,b-a,1-b])
def cubical_mask(width):
 ds=[abs((a-b+np.pi)%(2*np.pi)-np.pi) for a,b in zip([x,y,z],center)]
 def cube(radius):
  v=np.ones_like(x)
  for delta in ds:
   t=np.clip((radius+width-delta)/(2*width),0,1)
   v*=t*t*(3-2*t)
  return v
 a=cube(.4);b=cube(1.2);return np.array([a,b-a,1-b])
masks=np.stack([cubical_mask(.13),cubical_mask(.25)])
wlab=np.stack([weights*(lab==j) for j in range(3)])
def mom(x,y):
 M=np.einsum('rn,in,jn->rij',wlab,x,y,optimize=True);return (M+M.swapaxes(-1,-2))/2
def step(st,h):
 u,m,pp=st
 v0,w,a=ustate(u);u2=u+h*a/2;v2,w,b=ustate(u2);u3=u+h*b/2;v3,w,c=ustate(u3);u4=u+h*c;v4,w,e=ustate(u4)
 p1=ip(v0,pp);p2=ip(v2,pp+h*p1/2);p3=ip(v3,pp+h*p2/2);p4=ip(v4,pp+h*p3)
 un=u+h*(a+2*b+2*c+e)/6
 mn=np.stack([advect_mask(mm,h,v3,real(un)) for mm in m])
 return un,mn,pp+h*(p1+2*p2+2*p3+p4)/6
def ipmat(a,p):return ip(a.reshape(-1,*shape),p).reshape(*a.shape[:-3],p.shape[1])
K=ns['K'];M=fft.next_fast_len(N//2+3*K+1);M2=fft.next_fast_len(M+12)
fi=np.rint(fft.fftfreq(N)*N).astype(int);crop=fi%M;J=np.arange(N//2+1)
def pad(a,L=M):
 for ax in [-3,-2,-1]:a=resample(a,L,axis=ax)
 return a
def project_product(p,L=M):
 # Real interpolants including split Nyquist; truncate to actual K, exact normalization.
 c=fft.rfftn(p,axes=(-3,-2,-1))
 ii=fi%L
 c=np.take(np.take(np.take(c,ii,axis=-3),ii,axis=-2),J,axis=-1)*(N/L)**3
 return c*ns['mask']
def dh(a,i,L=M):
 ax=a.ndim-3+i;h=fft.rfft(a,axis=ax);f=np.arange(L//2+1,dtype=float);f[-1]=0 if L%2==0 else f[-1]
 sh=[1]*h.ndim;sh[ax]=len(f)
 return fft.irfft(h*(1j*f.reshape(sh)),n=L,axis=ax)
def strain_hat(fhat):
 vhat=curl(fhat)*inv
 # A[i,j] = i k_j vhat_i
 g=1j*vhat[:,None]*k[None,:]
 return (g+g.swapaxes(0,1))/2
def crop_strain(fhat):
 hh=strain_hat(fhat);return hh,real(hh)
def contract(x,S,y):return np.einsum('ijn,jn->in',S,y)
# Analytic alias trap: μ±=1/2±cos(23x)/4 and w=cos(15x)e_y.
def alias_check():
 n=48; xx=np.arange(n)*2*np.pi/n
 w=np.cos(15*xx); a=.5+.25*np.cos(23*xx);b=1-a
 nprod=np.fft.fft(a*w)/n;sumprod=np.fft.fft((a+b)*w)/n
 l=80;prodtrue=np.fft.fft(resample(a,l)*resample(w,l))/l
 return dict(native_alias10=abs(nprod[10]),padded_alias10=abs(prodtrue[10]),total10=abs(sumprod[10]),retained8=abs(prodtrue[8]))
rows=[];start=time.monotonic();previous=None
def sample(t,st,old):
 global previous
 u,m,pp=st;v,w,ud=ustate(u);A=grad(u);S=(A+A.swapaxes(0,1))/2;wp=ip(w,pp);vp=ip(v,pp);Sp=ipmat(S,pp)
 wt=real(curl(ud));ap=ip(wt,pp)+contract(vp,ipmat(grad(curl(u)),pp),vp)
 full=mom(wp,contract(wp,Sp,wp));G=mom(wp,wp)/2
 wpadded=pad(w);vpadded=pad(v);wtpadded=pad(wt)
 # larger padding audit at each archived sample for both widths, same fields.
 wlarge=pad(w,M2)
 result=[];errs=[];native=[];rate_w=[];rate_S=[];Sp_store=[];exact=[]
 for fam,mu in enumerate(m):
  donors=[];natives=[];total=np.zeros_like(S);paddiff=[];nativeerr=[]
  for j,mj in enumerate(mu):
   mup=pad(mj);Fhat=project_product(mup*wpadded);Sh,Sj=crop_strain(Fhat)
   Sjp=ipmat(Sj,pp);total+=Sj
   donors.append(mom(wp,contract(wp,Sjp,wp)))
   SN=real(strain_hat(hat(mj*w)));natives.append(mom(wp,contract(wp,ipmat(SN,pp),wp)))
   nativeerr.append(float(np.max(abs(SN-Sj))))
   Fhat2=project_product(pad(mj,M2)*wlarge,M2)
   paddiff.append(float(np.max(abs(real(strain_hat(Fhat2))-Sj))))
   if fam==0:
    # Independent material rate of the projected source strain, assuming exact advection of the label.
    # This uses actual w_t (projected NS), not a continuum substitute.
    mu_dot=-sum(vpadded[i]*dh(mup,i) for i in range(3))
    Fdt=project_product(mup*wtpadded+mu_dot*wpadded)
    Sjt=real(strain_hat(Fdt))
    Sjd=ipmat(Sjt,pp)
    for i in range(3):Sjd+=ipmat(real(1j*k[i]*Sh),pp)*vp[i]
    r1=mom(ap,contract(wp,Sjp,wp))+mom(wp,contract(ap,Sjp,ap))
    r2=mom(wp,contract(wp,Sjd,wp))
    rate_w.append(r1);rate_S.append(r2);Sp_store.append(Sjp)
    if previous is not None:
     pw,pS=previous[0],previous[1][j]
     dw=wp-pw;wbar=(wp+pw)/2;Sbar=(Sjp+pS)/2
     # exact two-time product splitting, same material particles, no time quadrature:
     # Δ(w⊗Sw)=Δw⊗avg(Sw)+avg(w)⊗[avg(S)Δw+ΔS avg(w)].
     de1=mom(dw,(contract(wp,Sjp,wp)+contract(pw,pS,pw))/2)+mom(wbar,contract(dw,Sbar,dw))
     de2=mom(wbar,contract(wbar,Sjp-pS,wbar))
     exact.append([de1.tolist(),de2.tolist()])
  result.append(np.array(donors).tolist());native.append(np.array(natives).tolist())
  errs.append(dict(field_sum=float(np.max(abs(total-S))),tensor_sum=float(np.max(abs(np.sum(donors,axis=0)-full))),padded_vs_larger=paddiff,native_vs_padded=nativeerr))
 row=dict(t=t,Z=zval(u),G=G.tolist(),stretch=full.tolist(),donor=result,native=native,errors=errs,volumes=m.mean(axis=(-3,-2,-1)).tolist(),event=0 if old is None else old['event'],rate_w=np.array(rate_w).tolist(),rate_S=np.array(rate_S).tolist(),exact_increment=exact)
 previous=(wp,Sp_store)
 if old is not None:
  row['archive_error']=float(np.max(abs(G-np.array(old['particle_G']))))
  print(N,round(t,5),'G err',row['archive_error'],'B padded',np.trace(np.array(result)[0,:,1],axis1=-2,axis2=-1).round(5),'sec',round(time.monotonic()-start,1),flush=True)
 rows.append(row);out.write_text(json.dumps(dict(N=N,dt=dt,nu=nu,M=M,M2=M2,alias_trap=alias_check(),scales=[.13,.25],rows=rows)))
st=(u,masks,points);t=0;archive=d['rows'];sample(t,st,archive[0])
for old in archive[1:]:
 tt=old['t']
 while t<tt-1e-10:
  h=min(dt,tt-t);st=step(st,h);t+=h
  if abs(t-tt)<1e-10:sample(t,st,old)
print('COMPLETE',N,len(rows),t,flush=True)
