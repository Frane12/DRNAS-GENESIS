"""Cross-check conservative and advected-product material strain rate."""
import sys,json,time,numpy as np
from pathlib import Path
src=Path(sys.argv[1]);out=Path(sys.argv[2])
ns={'__file__':str(Path(__file__).resolve().parent/'padded_donor_rate.py')}
prefix=Path(ns['__file__']).read_text().split('rows=[];start')[0]
exec(compile(prefix,ns['__file__'],'exec'),ns)
globals().update(ns)
def gate(st,t):
 u,m,pp=st;v,w,ud=ustate(u);V=pad(v);W=pad(w);wt=pad(real(curl(ud)));dw=[dh(W,i) for i in range(3)]
 a=wt+sum(V[i]*dw[i] for i in range(3))
 result=[]
 for mj in m[0]:
  mu=pad(mj)
  F=mu*W
  F_t=project_product(mu*wt-sum(V[i]*dh(mu,i) for i in range(3))*W)
  FC_t=project_product(mu*a)-sum(1j*k[i]*project_product(V[i]*F) for i in range(3))
  S1=real(strain_hat(F_t));S2=real(strain_hat(FC_t))
  # Independent uniform translation: exact convective cancellation for the chosen interpolants.
  c=np.array([.7,-1.1,.3]);fc=-sum(c[i]*1j*k[i]*project_product(F) for i in range(3));Sh=strain_hat(project_product(F))
  rigid=real(strain_hat(fc)+sum(c[i]*1j*k[i]*Sh for i in range(3)))
  result.append(dict(rate_max=float(np.max(abs(S1))),conservative_difference=float(np.max(abs(S1-S2))),rigid_translation=float(np.max(abs(rigid)))))
 print('gate',N,t,result,flush=True);return dict(t=t,results=result)
st=(u,masks,points);t=0;rows=[gate(st,t)]
for old in d['rows'][1:]:
 tt=old['t']
 while t<tt-1e-10:
  h=min(dt,tt-t);st=step(st,h);t+=h
 if abs(tt-.475)<1e-8:rows.append(gate(st,t));break
out.write_text(json.dumps(rows,indent=2))
