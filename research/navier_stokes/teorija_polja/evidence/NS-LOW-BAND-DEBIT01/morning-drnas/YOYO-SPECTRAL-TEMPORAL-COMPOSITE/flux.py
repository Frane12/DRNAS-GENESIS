"""Existing N192 and 30 mobile snapshots: signed physical Fourier cutoff identity.
MAC logged shells are separately audited with their own discrete moments.
Mobile continuum interpolants use same Leray and K=N//3-1 as prior panel.
No new simulations."""
import json,zipfile,hashlib
from pathlib import Path
import numpy as np,pandas as pd
from scipy import fft
base=Path('../mix-audit')
def getfft(raw):
 n=raw.shape[-1]; h=2*np.pi/n; k=fft.fftfreq(n)*n; z=fft.rfftfreq(n)*n
 ks=[z[None,None,:],k[None,:,None],k[:,None,None]]; k2=sum(x*x for x in ks);K=n//3-1
 HH=np.stack([fft.rfftn(raw[i].astype(float),workers=2) for i in range(3)])
 HH*=np.logical_and.reduce(np.broadcast_arrays(*(abs(x)<=K for x in ks)))
 for i in range(3):HH[i]*=np.exp(-.5j*h*ks[i])
 a=sum(ks[i]*HH[i] for i in range(3))
 a=np.divide(a,k2,out=a,where=k2!=0);a[0,0,0]=0
 for i in range(3):HH[i]-=ks[i]*a
 return HH,ks,k2,K
def direct(h,ks,k2,K,nu,t):
 n=h.shape[1];assert n>3*K
 z=fft.rfftfreq(n)*n;w=np.where((z==0)|(z==n/2),1.,2.)/n**6
 # native N>3K suffices for cubic transfer into active input band
 u=[fft.irfftn(h[i],s=(n,n,n),workers=2) for i in range(3)]
 om=[fft.irfftn(1j*(ks[(i+1)%3]*h[(i+2)%3]-ks[(i+2)%3]*h[(i+1)%3]),s=(n,n,n),workers=2) for i in range(3)]
 T=np.zeros_like(k2)
 e=.5*np.sum(abs(h)**2,axis=0)*w
 for i in range(3):
  j=(i+1)%3;l=(i+2)%3
  L=u[j]*om[l]-u[l]*om[j];lh=fft.rfftn(L,workers=2)
  T+=np.real(h[i].conj()*lh)*w
 Zk=2*k2*e;Z=float(Zk.sum()); E=float(e.sum()); H=float(np.sum(k2*(T-nu*Zk))); D=float(nu*np.sum(k2*Zk));P=float(np.sum(k2*T));Qk=T-nu*Zk
 # layer-cake exactly in variable s=K²; q(s)=sum Qk over k²>s;
 # unit intervals [j,j+1) and integer squared spectrum.
 kint=np.rint(k2).astype(int);assert np.max(abs(k2-kint))<1e-8
 qbin=np.bincount(kint.ravel(),weights=Qk.ravel())
 rbin=np.bincount(kint.ravel(),weights=(Qk-nu*Zk).ravel())
 qtail=np.cumsum(qbin[::-1])[::-1][1:];rtail=np.cumsum(rbin[::-1])[::-1][1:]
 layer=float(qtail.sum());double=float(rtail.sum());absolute=float(abs(qtail).sum())
 assert abs(layer-H)<1e-10*(1+abs(H))
 assert abs(double-(H-D))<1e-10*(1+abs(H)+D)
 m=Z/(2*E);V=float(np.sum(e*(k2-m)**2)/E);rr=V/m**2;eta=P/D
 M3=float(np.sum(e*(k2-m)**3)/E);BV=float(np.sum((k2-m)**2*T)/E)
 b=m*(1+rr);C3=float(np.sum(e*k2*(k2-b)**2)/E);mprime=P/E-2*nu*V
 Vprime=BV-2*nu*M3;rprime=Vprime/m**2-2*rr*mprime/m
 r_source=BV/m**2;r_debit=-2*nu*C3/m**2;r_drift=2*nu*m*rr*(1+rr)*(1-2*eta)
 var=dict(m=m,V=V,r=rr,eta=eta,M3=M3,BV=BV,C3=C3,mprime=mprime,rprime=rprime,source=r_source,defect_debit=r_debit,drift=r_drift,identity_defect=rprime-r_source-r_debit-r_drift,b=b,bprime=m*rprime+(1+rr)*mprime)
 assert abs(var['identity_defect'])<1e-8*(1+abs(rprime)+abs(r_source))
 kc=Z**(3/7);clip=np.minimum(k2,kc*kc)
 low=float(np.sum(clip*Qk));high=H-low
 gamma=float(np.sum(2*clip*e)/Z)
 cuts=[]
 for Kc in (.5,1,2,4,8,16,32,64,kc):
  a=k2>Kc*Kc
  pi=float(T[a].sum());zd=float(Zk[a].sum());q=float(Qk[a].sum())
  cuts.append(dict(K=float(Kc),Pi=pi,Zhigh=zd,kinetic_diss=nu*zd,Q=q,R_double=pi-2*nu*zd,Ehigh=float(e[a].sum()),H_high_unclipped=float(np.sum(k2[a]*Qk[a]))))
 return dict(t=t,E=E,Z_new=Z,P=P,D=D,H=H,Dprime=float(2*nu*np.sum(k2*k2*Qk)),variance=var,total_T=float(T.sum()),layer_H=layer,double_layer=double,double_defect=double-(H-D),signed_abs_layer=absolute,cancellation_fraction=1-abs(H)/absolute if absolute>0 else 0,Kstar=kc,H_low=low,Hhigh=high,gamma=gamma,cuts=cuts)
def logged(x,z):
 d=pd.read_csv(z.open('lab/shells.csv'));hist=pd.read_csv(z.open('history.csv'),usecols=['k','t','energy_mean','enstrophy_mean','P_mac','D','Y','resolution_flag']).set_index('k')
 records=[];cs=(2,4,8,16,32)
 for k,g in d.groupby('k'):
  r=hist.loc[k]; sums=g[['E','Z','P','D','T','energy_diss']].sum()
  assert abs(float(g.t.iloc[0])-r.t)<1e-8
  q=[]
  for K in cs:
   a=g[g.k_lower>=K]
   pi=float(a.T.sum()) if False else float(a['T'].sum())
   dis=float(a.energy_diss.sum())
   q.append(dict(K=K,Ehigh=float(a.E.sum()),Zhigh_old=float(a.Z.sum()),Pi=pi,diss=dis,Q=pi-dis,Hhigh=float(a.P.sum()-a.D.sum())))
  records.append(dict(k=float(k),t=float(r.t),H=float(sums.P-sums.D),H_log=float(r.Y),T_sum=float(sums['T']),E_error=float(sums.E-r.energy_mean),Z_error=float(sums.Z-r.enstrophy_mean),P_error=float(sums.P-r.P_mac),D_error=float(sums.D-r.D),cuts=q,flag=int(r.resolution_flag)))
 measures=[]
 t=np.array([r['t'] for r in records])
 for j,K in enumerate(cs):
  p=np.array([r['cuts'][j]['Pi'] for r in records]);diss=np.array([r['cuts'][j]['diss'] for r in records]);q=p-diss;e=np.array([r['cuts'][j]['Ehigh'] for r in records])
  # actual shell sample history only; quadrature residual recorded, no interpolation claim
  qp=float(np.trapezoid(np.maximum(q,0),t));qm=float(np.trapezoid(np.maximum(-q,0),t));ints=float(np.trapezoid(q,t))
  valid=np.flatnonzero(abs(q)>1e-12)
  switches=int(np.sum(np.sign(q[valid[1:]])!=np.sign(q[valid[:-1]]))) if len(valid)>1 else 0
  measures.append(dict(K=K,positive_sampled_integral=qp,negative_sampled_integral=qm,signed_sampled_integral=ints,stock_change=float(e[-1]-e[0]),quadrature_defect=ints-(e[-1]-e[0]),switches=switches,Pi_peak_t=float(t[np.argmax(p)]),diss_peak_t=float(t[np.argmax(diss)]),max_Pi=float(max(p)),max_diss=float(max(diss))))
 return dict(asset=x['asset'],params=x['params'],records=records,summary=measures)
native=json.load(open(base/'native.json'))
states=[];logs=[]
for x in native:
 n=int(x['params']['N']);nu=float(x['params']['nu'])
 with zipfile.ZipFile(base/x['asset']['name']) as z:
  rs=[]
  for f in x['field_results']:
   raw=np.frombuffer(z.read(f['field']),dtype='<f4').reshape(4,n,n,n)
   hh,ks,k2,K=getfft(raw)
   rs.append(dict(k=f['k'],flag=f['flag'],**direct(hh,ks,k2,K,nu,f['t'])))
  states.append(dict(asset=x['asset'],params=x['params'],states=rs))
  if not Path('mobile_logged_shells.json').exists():logs.append(logged(x,z))
 print(n,nu,'full states',len(rs),'max layer defect',max(abs(a['H']-a['layer_H']) for a in rs),flush=True)
Path('mobile_flux.json').write_text(json.dumps(states,indent=2))
if logs:Path('mobile_logged_shells.json').write_text(json.dumps(logs,indent=2))
rs=[]
for name,sha in [('t2.npz','900f29f31a9d04c8870c93ac11af33fa2cbadc911286b9ddce2d437bc90af426'),('t24.npz','4788f923d6919c396ccab4c4332f10624125bda9c0e8cdbaf92b196d5b876ae3'),('t28.npz','c5e15a3e02652813351771ee3e4b97658879764c10cf2cde9d59a45b9ec75bf8')]:
 p=Path('../lamb-audit')/name;assert hashlib.file_digest(p.open('rb'),'sha256').hexdigest()==sha
 with np.load(p,allow_pickle=False) as ck:h=ck['h'];n=int(ck['n']);t=float(ck['t']);nu=float(ck['nu'])
 k=fft.fftfreq(n)*n;z=fft.rfftfreq(n)*n;ks=[k[:,None,None],k[None,:,None],z[None,None,:]];k2=sum(x*x for x in ks)
 rs.append(dict(source_sha=sha,**direct(h,ks,k2,63,nu,t)))
Path('n192_flux.json').write_text(json.dumps(rs,indent=2))
