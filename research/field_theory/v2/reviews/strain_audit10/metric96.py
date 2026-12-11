import numpy as np,zipfile,json,hashlib,sys
from pathlib import Path
p=(Path(sys.argv[1]) if len(sys.argv)>1 else Path('/mnt/data'))/'audit_16449161565.zip'; assert hashlib.sha256(p.read_bytes()).hexdigest()=='0411f2245a716e31a742bc3c3cebe2f142bb89165b85cc26e192d7369d0e43da'
with zipfile.ZipFile(p) as z: assert z.testzip() is None; r=json.loads(z.read('trace.json'))
F=np.array([a['particles']['F'] for a in r]);S=np.array([a['particles']['strain'] for a in r]);t=np.array([a['t'] for a in r]);nu=.04; E=np.array([a['E'] for a in r]);g=F.swapaxes(-1,-2)@F;gd=2*F.swapaxes(-1,-2)@S@F; U,s,Vt=np.linalg.svd(F); St=U.swapaxes(-1,-2)@S@U; d=2*nu*np.sum(S*S,axis=(-1,-2)); d1=2*nu*np.sum(np.diagonal(St,axis1=-2,axis2=-1)**2,axis=-1); d2=4*nu*np.sum(np.triu(St,1)**2,axis=(-1,-2)); invg_gd=np.linalg.solve(g,gd); raw=nu/2*np.trace(invg_gd@invg_gd,axis1=-2,axis2=-1)
# The raw metric inverse is prone to catastrophic cancellation at large condition number.
rows=[]
for i in range(2,len(t)-2):
 h=t[i+1]-t[i]; gd_fd=(-g[i+2]+8*g[i+1]-8*g[i-1]+g[i-2])/(12*h); Fd=(-F[i+2]+8*F[i+1]-8*F[i-1]+F[i-2])/(12*h); Afd=Fd@np.linalg.inv(F[i]); Sfd=(Afd+Afd.swapaxes(-1,-2))/2
 def rel(x,y):return float(np.linalg.norm(x-y)/np.linalg.norm(y))
 rows.append(dict(t=float(t[i]),gdot_relative=rel(gd_fd,gd[i]),strain_from_Fdot_relative=rel(Sfd,S[i]),max_condF=float(np.linalg.cond(F[i]).max()),raw_metric_relative=rel(raw[i],d[i]),Qtail=r[i]['Qtail']))
result=dict(archive=16449161565,N=96,dt=.001,nu=nu,points=int(d.size),split_relative=float(np.linalg.norm(d1+d2-d)/np.linalg.norm(d)),raw_metric_relative=float(np.linalg.norm(raw-d)/np.linalg.norm(d)),rows=rows)
print(json.dumps(result,indent=2))
