import numpy as np,json
from scipy.fft import fftn,ifftn,fftfreq
N=32;nu=.004;dt=.02
x=np.arange(N)*2*np.pi/N; X,Y,Z=np.meshgrid(x,x,x,indexing='ij')
u=np.array([np.sin(Z)+np.cos(Y),np.sin(X)+np.cos(Z),np.sin(Y)+np.cos(X)])
ks=np.rint(fftfreq(N)*N).astype(int);k=np.array(np.meshgrid(ks,ks,ks,indexing='ij'));k2=np.sum(k*k,axis=0);mask=np.max(abs(k),axis=0)<=(N-1)//3
ft=lambda a:fftn(a,axes=(-3,-2,-1)); inv=lambda a:ifftn(a,axes=(-3,-2,-1)).real
curl=lambda v:np.cross(1j*k,v,axisa=0,axisb=0,axisc=0)
proj=lambda v:(v-k*np.sum(k*v,axis=0)/np.where(k2==0,1,k2))*mask
def rhs(v):return proj(ft(np.cross(inv(v),inv(curl(v)),axisa=0,axisb=0,axisc=0)))-nu*k2*v
v0=ft(u); v=v0.copy();rows=[]
for j in range(41):
 w=inv(curl(v)).reshape(3,-1);wt=inv(curl(rhs(v))).reshape(3,-1)
 G=w@w.T/(2*N**3); B=(w@wt.T+wt@w.T)/(2*N**3)
 rows.append(dict(t=j*dt,Geig=np.linalg.eigvalsh(G).tolist(),Beig=np.linalg.eigvalsh(B).tolist(),exact_field_error=float(np.linalg.norm(v-np.exp(-nu*j*dt)*v0)/np.linalg.norm(v0)),whole_box_B_error=float(np.max(abs(B+2*nu*G)))))
 if j<40:
  a=rhs(v);b=rhs(v+dt*a/2);c=rhs(v+dt*b/2);d=rhs(v+dt*c);v+=dt*(a+2*b+2*c+d)/6
assert max(max(r['Beig']) for r in rows)<0
assert max(r['exact_field_error'] for r in rows)<1e-10
json.dump(rows,open('beltrami.json','w'))
print('PASS',max(r['exact_field_error'] for r in rows),max(r['whole_box_B_error'] for r in rows))
