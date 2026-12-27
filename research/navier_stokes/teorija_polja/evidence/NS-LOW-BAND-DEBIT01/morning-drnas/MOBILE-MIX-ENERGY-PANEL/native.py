"""Audit all six exported GitHub mobile MAC simulations from hash-verified ZIP.
Exact semi-discrete heat comparator; no new NS integration."""
import hashlib,json,glob,zipfile,io,re
from pathlib import Path
import numpy as np,pandas as pd
from scipy import fft
assets=json.load(open('verified_assets.json'))
releases=json.load(open('releases.json'))
digests={a['name']:a['digest'] for r in releases for a in r['assets']}
select=['k','t','energy_mean','enstrophy_mean','D','P_mac','Y','J_plus','J_plus_rate','energy_balance','high_Z_fraction','resolution_flag','h_over_eta','spectrum_age','omega_fourth','omega_max']
def setup(n):
 h=2*np.pi/n; k=fft.fftfreq(n)*n; x=fft.rfftfreq(n)*n
 ks=[x[None,None,:],k[None,:,None],k[:,None,None]]
 lam=sum(4*np.sin(q*h/2)**2/h**2 for q in ks)
 weight=np.where((x==0)|(x==n/2),1.,2.)/n**6
 return h,ks,lam,weight
def moment(h,lam,w):
 e=.5*np.sum(abs(h)**2,axis=0)*w
 return np.array([e.sum(),(e*lam).sum(),(e*lam**2).sum()])
def ip(a,b,lam,w,m):
 return float(np.sum(np.real(np.sum(a.conj()*b,axis=0))*w*lam**m))
def cmp(a,b,ta,tb,nu,lam,w):
 lag=tb-ta
 heat=a*np.exp(-nu*lam*lag); diff=b-heat
 m0=moment(a,lam,w);m1=moment(b,lam,w);mh=moment(heat,lam,w)
 f=np.array([1.,1.,2*nu]);m0*=f;m1*=f;mh*=f
 cross=np.array([ip(heat,diff,lam,w,j) for j in range(3)])*f
 ss=np.array([.5*ip(diff,diff,lam,w,j) for j in range(3)])*f
 assert np.max(abs(m1-mh-cross-ss))<1e-8*np.max(abs(m1-mh)+1)
 act=m0[0]-m1[0];ref=m0[0]-mh[0]
 return dict(start=ta,end=tb,lag=lag,actual_loss=act,heat_loss=ref,extra_loss=act-ref,extra_pct=100*(act-ref)/ref if ref>0 else None,moments=[dict(name=j,start=float(a),actual=float(b),heat=float(c),cross=float(d),impulse=float(e),defect=float(b-c-d-e)) for j,a,b,c,d,e in zip(('E','Z','D'),m0,m1,mh,cross,ss)])
result=[]
for a in assets:
 p=Path(a['name'])
 with zipfile.ZipFile(p) as z:
  state=json.loads(z.read('state.json'));n=state['N'];assert state['dimension']==3 and state['field_included']
  params=dict(line.split('=',1) for line in z.read('parameters.txt').decode().splitlines() if '=' in line)
  nu=float(params['nu']); h,ks,lam,w=setup(n)
  csv=z.read('history.csv'); csv_name='-'.join(p.name.split('-')[:-1])+'.csv'; cs=hashlib.sha256(csv).hexdigest(); assert digests[csv_name]=='sha256:'+cs
  df=pd.read_csv(io.BytesIO(csv),usecols=select); del csv
  assert df.k.is_unique and np.all(np.diff(df.t)>0)
  df=df.set_index('k')
  times=df.t.to_numpy();Z=df.enstrophy_mean.to_numpy();Y=df.P_mac.to_numpy()-df.D.to_numpy()
  jr=np.maximum(Y,0)**2/Z**3;J=float(np.trapezoid(jr,times))
  im=int(np.argmax(Z));peak_k=int(df.index[im]); pmax=int(np.argmax(df.omega_max));f=df.iloc[-1]
  pos=np.flatnonzero(Y>0);last=int(pos[-1]) if len(pos) else None
  ffiles=sorted([(int(re.search(r'field_(\d+)\.f32',x).group(1)),x) for x in z.namelist() if re.search(r'lab/field_\d+\.f32$',x)]+[(int(state['step']),'state.f32')])
  ev=pd.read_csv(z.open('lab/events.csv'))
  rows=[];pairs=[];prev=None;first=None
  for k,fn in ffiles:
   if fn!='state.f32':
    ref=ev[(ev.k==k)&(ev.full_file==fn.split('/')[-1])];assert len(ref)>=1 and abs(float(ref.t.iloc[0])-df.loc[k,'t'])<1e-9
   raw=np.frombuffer(z.read(fn),dtype='<f4').reshape(4,n,n,n)
   faces=raw[:3].astype('float64'); hh=np.stack([fft.rfftn(c,workers=2) for c in faces])
   mm=moment(hh,lam,w); E,Zf,D=float(mm[0]),float(mm[1]),float(2*nu*mm[2])
   r=df.loc[k];target=np.array([r.energy_mean,r.enstrophy_mean,r.D]);obs=np.array([E,Zf,D]);rel=abs(obs-target)/np.maximum(abs(target),1e-30)
   div=(faces[0]-np.roll(faces[0],1,2)+faces[1]-np.roll(faces[1],1,1)+faces[2]-np.roll(faces[2],1,0))/h
   ek=.5*np.sum(abs(hh)**2,axis=0)*w;hi=sum(x*x for x in ks)>=16**2
   rows.append(dict(k=k,t=float(r.t),field=fn,E=E,Z=Zf,D=D,relative_E_Z_D=list(map(float,rel)),div_rms=float(np.mean(div**2)**.5),mean_pressure=float(np.mean(raw[3],dtype=float)),k16_energy_frac=float(ek[hi].sum()/E),k16_D_frac=float((ek*lam**2)[hi].sum()/mm[2]),logged_P=float(r.P_mac),logged_H=float(r.Y),logged_J=float(r.J_plus),flag=int(r.resolution_flag),spectrum_age=int(r.spectrum_age),high_Z_fraction=float(r.high_Z_fraction),h_over_eta=float(r.h_over_eta)))
   del raw,faces,div
   if prev is not None and r.t>prev[1]:pairs.append(cmp(prev[0],hh,prev[1],float(r.t),nu,lam,w))
   if first is None:first=(hh,float(r.t))
   prev=(hh,float(r.t))
  span=cmp(first[0],prev[0],first[1],prev[1],nu,lam,w)
  result.append(dict(asset=a,params=params,csv_sha=cs,csv_rows=len(df),peak=dict(k=peak_k,t=float(times[im]),Z=float(df.iloc[im].enstrophy_mean),Z_initial=float(df.iloc[0].enstrophy_mean)),omega_peak=dict(t=float(times[pmax]),omega=float(df.iloc[pmax].omega_max)),J_recomputed=J,J_logged=float(f.J_plus),max_energy_balance=float(np.max(abs(df.energy_balance))),last_positive_t=float(times[last]) if last is not None else None,T=float(f.t),field_results=rows,pairs=pairs,span=span))
 print(p.name,params['scene'],n,nu,'J',J,'peak',times[im],'last positive',times[last] if last is not None else None,'field error',max(max(x['relative_E_Z_D']) for x in rows),'pair extra%',[(round(x['start'],3),round(x['end'],3),round(x['extra_pct'],1),round(x['moments'][2]['actual']/x['moments'][2]['heat'],2)) for x in pairs],flush=True)
 del first,prev,hh,ek
Path('native.json').write_text(json.dumps(result,indent=2))
