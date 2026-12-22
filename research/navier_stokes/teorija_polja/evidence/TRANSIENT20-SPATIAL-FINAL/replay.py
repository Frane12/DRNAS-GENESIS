import json,io,zipfile,hashlib
import numpy as np
from pathlib import Path
import sys
if len(sys.argv)!=4:raise SystemExit("usage: python replay.py TG96.zip TG64.zip TG64_HALF.zip")
SOURCES=[(i,s,p) for (i,s),p in zip([[17585649596,"sha256:43acb1501f8072570340a5d2e8e1def91f7c83a18ac635219ca06c7454c62b8b"],[17568569592,"sha256:91ca188af03359f711ac794c003314f9d87c5c25bcf5008db17dab89eefe9e83"],[17574616993,"sha256:9b6e73eb20f944e88e2505335ce618a4ee2e0224a758ce2e77836068eb4787f8"]],sys.argv[1:])]
out={}
for i,sha,url in SOURCES:
 b=Path(url).read_bytes(); assert hashlib.sha256(b).hexdigest()==sha[7:]; f=zipfile.ZipFile(io.BytesIO(b));assert f.testzip() is None
 def get(s):return f.read(next(k for k in f.namelist() if k.endswith(s)))
 rows=[json.loads(line) for line in get('/stream.jsonl').splitlines()]
 a={k:np.array([r[k] for r in rows]) for k in rows[0] if isinstance(rows[0][k],(int,float))}
 t=a['t']; b=a['P'];d=a['D'];z=a['Z'];H=b-d;F=H/z**2
 roots=[]
 for j in np.nonzero(H[1:]*H[:-1]<0)[0]:
  roots.append((float(t[j]-H[j]*(t[j+1]-t[j])/(H[j+1]-H[j])),int(np.sign(H[j+1]))))
 G=b.clip(0)**4/(z*z*(d/.01)**3)
 def dose(l,u):
  x=np.r_[l,t[(t>l)&(t<u)],u]
  interp=lambda g:np.interp(x,t,g)
  P={k:2*z**3*a[k] for k in ('U_stretch','U_deform','U_transport','U_pressure','U_visc')}
  S=dict(**P,P_residual=a['Pdot']-sum(P.values()),minus_Dstretch=-a['Ddot_stretch'],minus_Dtransport=-a['Ddot_transport'],minus_Dvisc=-a['Ddot_visc'],minus_Dresidual=-a['Ddot']+a['Ddot_stretch']+a['Ddot_transport']+a['Ddot_visc'])
  return dict(window=[l,u],delta_B=float(interp(b)[-1]-interp(b)[0]),delta_D=float(interp(d)[-1]-interp(d)[0]),delta_H=float(interp(H)[-1]-interp(H)[0]),signed_H_components={k:float(np.trapezoid(interp(v),x)) for k,v in S.items()},J=float(np.trapezoid(interp(F).clip(0)**2*interp(z),x)),delta_G=float(interp(G)[-1]-interp(G)[0]))
 e=[]
 for l,u in zip(roots[::2],roots[1::2]):
  assert l[1]==1 and u[1]==-1
  sel=np.flatnonzero((t>=l[0])&(t<=u[0])); tB=float(t[sel[np.argmax(b[sel])]]);td=float(t[sel[np.argmax(d[sel])]])
  e.append(dict(t_B=tB,t_D_in_wave=td,whole=dose(l[0],u[0]),final_slice=dose(tB,u[0])))
 out[i]={'sha':sha,'n':len(t),'T':float(t[-1]),'spec':json.loads(get('/spec.json')),'H_final':float(H[-1]),'max_tail':float(a['tail_enstrophy'].max()),'global_J_total_samples':float(np.trapezoid(F.clip(0)**2*z,t)),'global_G_peak':(float(t[G.argmax()]),float(G.max())),'global_D_peak':(float(t[d.argmax()]),float(d.max())),'e':e,'common_fixed':dose(2.1475,2.1666822451016596)}
print(json.dumps(out,allow_nan=False))
