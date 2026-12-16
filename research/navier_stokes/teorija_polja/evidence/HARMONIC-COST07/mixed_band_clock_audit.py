"""Archived snapshot audit, exact mixed high-band enstrophy and energy clock.
T3 physical domain integrals, not an R3 certificate or new DNS evolution.
Usage: python mixed_band_clock_audit.py checkpoint96.zip checkpoint128.zip
"""
import io,json,zipfile,hashlib,sys
from pathlib import Path
import numpy as np
import scipy.fft as ft
VOL=(2*np.pi)**3; NU=.015

def audit(p):
 p=Path(p); sha=hashlib.sha256(p.read_bytes()).hexdigest()
 with zipfile.ZipFile(p) as z:
  assert z.testzip() is None; raw=z.read('fourier-checkpoints.npz')
 rows=[]; data=np.load(io.BytesIO(raw))
 for name in data.files:
  U=data[name]; n=U.shape[1]; k=ft.fftfreq(n,1/n); ks=[k[:,None,None],k[None,:,None],k[None,None,:]]; k2=sum(x*x for x in ks); modal=np.sum(abs(U)**2,axis=0); Y=VOL*float((k2*modal).sum()); X=VOL*float((k2*k2*modal).sum())
  inv=lambda a:ft.ifftn(a,axes=(-3,-2,-1),workers=2).real*n**3
  for M in (8,16,32):
   mh=k2>=M*M; ml=~mh; edge=(k2>=M*M)&(k2<4*M*M); e=VOL*float(modal[mh].sum()); Yh=VOL*float((k2*modal)[mh].sum()); Xh=VOL*float((k2*k2*modal)[mh].sum()); Yl=VOL*float((k2*modal)[ml].sum()); mu=Yh/e if e else 0.; variance=max(0.,Xh-Yh*mu)
   v=inv(U*ml); w=inv(U*mh); Aw=inv(U*k2*mh); we=inv(U*edge); F=np.zeros(4); G=np.zeros(4); Fe=0.; Hc=0.; W2=0.
   # order ll, lh (low advector), hl (high advector), hh
   for c in range(3):
    nv=[np.zeros_like(w[0]) for _ in range(4)]
    for d in range(3):
     dv=inv(1j*ks[d]*U[c]*ml); dw=inv(1j*ks[d]*U[c]*mh)
     nv[0]+=v[d]*dv; nv[1]+=v[d]*dw; nv[2]+=w[d]*dv; nv[3]+=w[d]*dw
    for i,ni in enumerate(nv):
     F[i]-=VOL*np.mean(w[c]*ni); G[i]-=2*VOL*np.mean(Aw[c]*ni)
    Fe-=VOL*np.mean(we[c]*nv[0]); Hc-=2*VOL*np.mean((Aw[c]-mu*w[c])*nv[3]); W2+=VOL*np.mean((Aw[c]-mu*w[c])**2)
   edot=2*(F.sum()-NU*Yh); Ydot=G.sum()-2*NU*Xh
   eclock=(edot/e-(2*F[0]/e+2*F[2]/e-2*NU*mu)) if e>1e-14 else None
   muclock=(Ydot/Yh-edot/e-((G[3]-2*NU*variance)/Yh+G[:3].sum()/Yh-2*(F[0]+F[2])/e)) if e>1e-14 and Yh>1e-14 else None
   rows.append(dict(n=n,name=name,M=M,e=e,Y=Y,X=X,Yh=Yh,Yl=Yl,Xh=Xh,mu=mu,V=variance,sigma=variance/Xh if Xh else 0.,F=F.tolist(),G=G.tolist(),F_edge=Fe,edge_defect=abs(Fe-F[0]),energy_transport_defect=max(abs(F[1]),abs(F[3])),H_center_defect=abs(Hc-G[3]),V_center_defect=abs(W2-variance),energy_log_defect=eclock,frequency_log_defect=muclock))
   del v,w,Aw,we,nv,dv,dw
  print(n,name,'done',flush=True)
 return dict(path=p.name,sha256=sha,npz_sha256=hashlib.sha256(raw).hexdigest(),rows=rows)
if __name__=='__main__':
 out=dict(scope='T3 archived physical domain integrals on original grids; snapshots only',nu=NU,archives=[audit(p) for p in sys.argv[1:]])
 Path(__file__).with_name('mixed_band_clock_results.json').write_text(json.dumps(out,indent=2)+'\n')
 rows=[r for a in out['archives'] for r in a['rows']]; active=[r for r in rows if r['e']>1e-14]
 for k in ('edge_defect','energy_transport_defect','H_center_defect','V_center_defect','energy_log_defect','frequency_log_defect'):
  print(k,max(abs(r[k]) for r in active if r[k] is not None))
 for a in out['archives']:
  for r in a['rows'][-3:]:print(r['n'],r['M'],'F',r['F'],'G',r['G'],'sigma',r['sigma'],'H/2nuX',r['G'][3]/(2*NU*r['X']))
