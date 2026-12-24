import numpy as np, scipy.fft as fft, zipfile,csv,io,glob,json,hashlib,sys,os,gc
from pathlib import Path
root=Path(sys.argv[1] if len(sys.argv)>1 else '.')
p=next(root.glob('*.zip')); cp=next(root.glob('*.csv'))
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(2**20),b''): h.update(b)
 return h.hexdigest()
z=zipfile.ZipFile(p)
bad=z.testzip(); assert bad is None,bad
meta=json.loads(z.read('state.json')); N=meta['N']; h=2*np.pi/N; nu=.001
raw=z.read('state.f32')
u=np.frombuffer(raw,'<f4').reshape(4,N,N,N)[:3].astype('d')
p0=np.frombuffer(raw,'<f4').reshape(4,N,N,N)[3].astype('d'); del raw
rows=list(csv.DictReader(io.TextIOWrapper(z.open('history.csv')))); r=rows[meta['step']]; assert float(r['t'])==meta['t']
assert cp.read_bytes().startswith(z.read('history.csv'))
axes=[2,1,0]; roll=lambda a,d,s:np.roll(a,s,axis=axes[d])
plus=lambda a,d:roll(a,d,-1)
minus=lambda a,d:roll(a,d,1)
cen=lambda a,d:(plus(a,d)-minus(a,d))/(2*h)
fw=lambda a,d:(plus(a,d)-a)/h
bw=lambda a,d:(a-minus(a,d))/h
avgp=lambda a,d:.5*(a+plus(a,d))
avgm=lambda a,d:.5*(a+minus(a,d))
lap=lambda a:sum((plus(a,d)+minus(a,d)-2*a)/h**2 for d in range(3))
mean=lambda a:float(np.mean(a,dtype='d'))
dot=lambda a,b:sum(mean(x*y) for x,y in zip(a,b))
norm2=lambda a:dot(a,a)
def macdiv(a):return sum(bw(a[i],i) for i in range(3))
def maccurl(a):return [fw(a[2],1)-fw(a[1],2),fw(a[0],2)-fw(a[2],0),fw(a[1],0)-fw(a[0],1)]
def adv(a):
 out=[]
 for i in range(3):
  v=np.zeros_like(a[0])
  for j in range(3):
   flux=avgp(a[i],j)*avgp(a[j],i)
   v+=bw(flux,j)
  out.append(v)
 return out
def advt(a,b):
 out=[]
 for i in range(3):
  v=np.zeros_like(a[0])
  for j in range(3):
   flux=avgp(a[i],j)*avgp(b[j],i)+avgp(b[i],j)*avgp(a[j],i)
   v+=bw(flux,j)
  out.append(v)
 return out
def solve_p(rhs):
 rh=fft.rfftn(rhs,workers=2)
 k=np.arange(N); q=4*np.sin(np.pi*k/N)**2/h**2
 eig=q[:,None,None]+q[None,:,None]+q[None,None,:N//2+1]
 eig[0,0,0]=1; rh/=-eig; rh[0,0,0]=0
 return fft.irfftn(rh,s=rhs.shape,workers=2)
out={}
uc=[avgm(u[i],i) for i in range(3)]
G=[[(bw(u[i],i) if i==j else cen(uc[i],j)) for j in range(3)] for i in range(3)]
om=[G[2][1]-G[1][2],G[0][2]-G[2][0],G[1][0]-G[0][1]]
S=[[.5*(G[i][j]+G[j][i]) for j in range(3)] for i in range(3)]
v=[sum(S[i][j]*om[j] for j in range(3)) for i in range(3)]
Pcent=dot(om,v)
trG2=sum(G[i][j]*G[j][i] for i in range(3) for j in range(3))
diag=[(plus(p0,i)+minus(p0,i)-2*p0)/h**2 for i in range(3)]
tr=sum(diag); om2=sum(x*x for x in om)
piso=-mean(tr*om2)/3
pall=-sum(mean(om[i]*om[i]*diag[i]) for i in range(3))
for i in range(3):
 for j in range(i+1,3): pall-=2*mean(om[i]*om[j]*cen(cen(p0,i),j))
out.update(P_center=Pcent,stretch2=norm2(v),pressure_iso=piso,pressure_signed=pall,pressure_aniso=pall-piso,pressure_poisson_rms=float(np.sqrt(mean((tr+trG2)**2))),gradient_trace_rms=float(np.sqrt(mean(sum(G[i][i] for i in range(3))**2))),visc_omega=2*nu*sum(mean(lap(om[i])*v[i]) for i in range(3)),visc_strain=nu*sum(mean(om[i]*om[j]*lap(S[i][j])) for i in range(3) for j in range(3)))
keys=['P_center','stretch2','pressure_iso','pressure_signed','pressure_aniso','pressure_poisson_rms','gradient_trace_rms','visc_omega','visc_strain']
out['comparison']={x:{'reconstructed':out[x],'CSV':float(r[x]),'rel_error':abs(out[x]-float(r[x]))/max(abs(float(r[x])),1e-14)} for x in keys}
print(json.dumps(out,indent=2))