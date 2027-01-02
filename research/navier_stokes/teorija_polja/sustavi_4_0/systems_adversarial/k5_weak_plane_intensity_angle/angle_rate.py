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
# Reuse independent padded strain-rate values on archived nodes only; extra nodes calculated directly.
prior=json.load(open(root/f'padded{N}.json'))['rows']
dense=json.load(open(root/f'dense{"48half" if N==48 else "64"}.json'))['rows']
archive=d['rows'];start=time.monotonic();rows=[];previous=[None,None]
def sample(t,st,old):
 u,m,pp=st;v,w,ud=ustate(u);wp=ip(w,pp);vp=ip(v,pp);wt=real(curl(ud));ap=ip(wt,pp)+contract(vp,ipmat(grad(curl(u)),pp),vp)
 m2=np.sum(wp*wp,axis=0); alpha=np.divide(np.sum(wp*ap,axis=0),m2,out=np.zeros_like(m2),where=m2>0)
 n=np.divide(wp,np.sqrt(m2),out=np.zeros_like(wp),where=m2>0)
 ar=alpha*wp;ao=ap-ar
 # Independent timing calculation: actual projected trajectory B at marker samples, matching previous dense definition.
 actual_B=mom(wp,ip(wt+np.sum(grad(curl(u))*v,axis=1),pp))
 oldB=min(dense,key=lambda v:abs(v['t']-t));assert abs(oldB['t']-t)<1e-8
 G=mom(wp,wp)/2;wpadded=pad(w);vpadded=None;wtpadded=None;near= t<=.0650001 or .275-1e-9<=t<=.35+1e-9
 oldp=min(prior,key=lambda v:abs(v['t']-t));match=abs(oldp['t']-t)<1e-10
 result=[]
 for fam,mu in enumerate(m):
  values=[];strength=[];angular=[];strain=[];exact=[];cross=[];Sp_store=[];rerr=[]
  for j,mj in enumerate(mu):
   mup=pad(mj);Fhat=project_product(mup*wpadded);Sh,Sj=crop_strain(Fhat);Sjp=ipmat(Sj,pp);Sp_store.append(Sjp)
   Sw=contract(wp,Sjp,wp)
   val=mom(wp,Sw);r1=mom(ar,Sw)+mom(wp,contract(ar,Sjp,ar));r2=mom(ao,Sw)+mom(wp,contract(ao,Sjp,ao));full=mom(ap,Sw)+mom(wp,contract(ap,Sjp,ap))
   rerr.append(float(np.max(abs(r1+r2-full))))
   # trace angular cross-check using J=ω×a.
   J=np.cross(wp,ap,axisa=0,axisb=0,axisc=0);torque=np.cross(wp,Sw,axisa=0,axisb=0,axisc=0)
   chk=np.divide(2*np.sum(J*torque,axis=0),m2,out=np.zeros_like(m2),where=m2>0);cross.append(float(np.max(abs(wlab@chk-np.trace(r2,axis1=-2,axis2=-1)))))
   if fam==0 and match:
    rs=np.array(oldp['rate_S'])[j]
    rerr.append(float(np.max(abs(full-np.array(oldp['rate_w'])[j]))))
   elif near or fam==0:
    if vpadded is None:vpadded=pad(v);wtpadded=pad(wt)
    mu_dot=-sum(vpadded[i]*dh(mup,i) for i in range(3));Fdt=project_product(mup*wtpadded+mu_dot*wpadded)
    Sjd=ipmat(real(strain_hat(Fdt)),pp)
    for i in range(3):Sjd+=ipmat(real(1j*k[i]*Sh),pp)*vp[i]
    rs=mom(wp,contract(wp,Sjd,wp))
   else:rs=None
   values.append(val.tolist());strength.append(r1.tolist());angular.append(r2.tolist());strain.append(None if rs is None else rs.tolist())
   if previous[fam] is not None:
    pm,pn,pw,pS=previous[fam][0],previous[fam][1],previous[fam][2],previous[fam][3][j]
    dm=m2-pm;mb=(m2+pm)/2;Sb=(Sjp+pS)/2;dS=Sjp-pS
    # ΔM = sym(Δm Nbar Sbar + mbar ΔN Sbar + Wbar ΔS)
    a1=.5*(mom(dm*n,contract(n,Sb,n))+mom(dm*pn,contract(pn,Sb,pn)))
    a2=mom(mb*n,contract(n,Sb,n))-mom(mb*pn,contract(pn,Sb,pn))
    a3=.5*(mom(wp,contract(wp,dS,wp))+mom(pw,contract(pw,dS,pw)))
    # exact zero endpoint convention is arbitrary; record counts, combined contribution would be preferred there.
    exact.append([a1.tolist(),a2.tolist(),a3.tolist()])
  previous[fam]=(m2,n,wp,Sp_store)
  result.append(dict(value=values,strength=strength,angular=angular,strain=strain,exact=exact,split_error=rerr,angular_cross_error=cross))
 row=dict(t=t,Z=zval(u),G=G.tolist(),actual_B=actual_B.tolist(),B_error=float(np.max(abs(actual_B-np.array(oldB['B'])))),min_w2=float(m2.min()),zero_count=int(np.sum(m2==0)),event=old['event'] if old is not None else 0,archive_node=match,result=result)
 rows.append(row);out.write_text(json.dumps(dict(N=N,dt=dt,M=M,scales=[.13,.25],rows=rows)))
 if old is not None:print(N,round(t,5),'B err',row['B_error'],'B own rates',np.trace(np.array(result[0]['strength'])[1,1]),np.trace(np.array(result[0]['angular'])[1,1]),'sec',round(time.monotonic()-start,1),flush=True)
st=(u,masks,points);t=0;sample(t,st,archive[0])
for old in archive[1:]:
 tt=old['t']
 while t<tt-1e-10:
  h=min(dt,tt-t);st=step(st,h);t+=h
  at=abs(t-tt)<1e-10
  if at or t<=.0650001 or .275-1e-9<=t<=.35+1e-9:sample(t,st,old if at else None)
print('COMPLETE',N,len(rows),t,flush=True)
