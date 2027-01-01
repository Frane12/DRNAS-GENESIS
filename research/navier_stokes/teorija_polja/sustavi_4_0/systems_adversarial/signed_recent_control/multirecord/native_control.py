"""Full 3D independent spatial control, same oblique field; velocity only."""
import argparse,json,numpy as np
from scipy import fft
def run(N,dt,nu,eps,J,T,out):
 lens=np.sqrt([3.,2.,6.]);V=(2*np.pi)**3/np.prod(lens);N=np.array(N);K=(N-1)//3
 ns=[np.rint(fft.fftfreq(n)*n).astype(int) for n in N];kn=np.array(np.meshgrid(*ns,indexing='ij'));k=kn*lens[:,None,None,None];k2=np.sum(k*k,0);inv=np.divide(1.,k2,out=np.zeros_like(k2),where=k2>0);mask=np.all(abs(kn)<=K[:,None,None,None],axis=0)
 def I(a):return fft.ifftn(a,axes=(-3,-2,-1),workers=1).real*np.prod(N)
 def F(a):return fft.fftn(a,axes=(-3,-2,-1),workers=1)/np.prod(N)
 def proj(a):return (a-k*np.sum(k*a,0)*inv)*mask
 def rhs(u):return proj(F(np.cross(I(u),I(1j*np.cross(k,u,axis=0)),axis=0)))-nu*k2*u
 X,Y,Z=np.meshgrid(*[2*np.pi*np.arange(n)/n for n in N],indexing='ij')
 u=proj(F(np.array([np.sin(Y)+eps*np.cos(Z),eps*(np.sin(X)+np.sin(Z)),np.sin(X)])))
 def z(u):return V*np.sum(abs(1j*np.cross(k,u,axis=0))**2)/2
 def energy(u):return V*np.sum(abs(u)**2)/2
 R0=z(u);j=0;rows=[]
 for i in range(round(T/dt)+1):
  t=i*dt;zz=z(u);jump=bool(zz>=R0*2**(j+1))
  if jump or i%max(1,round(.5/dt))==0:
   edge=np.any(abs(kn)>=K[:,None,None,None],axis=0)&mask
   row=dict(t=t,Z=float(zz),E=float(energy(u)),ratio=float(zz/R0),edge_enstrophy=float(V*np.sum(abs(1j*np.cross(k,u,axis=0)[:,edge])**2)/(2*zz)) if False else float(V*np.sum(abs((1j*np.cross(k,u,axis=0))[:,edge])**2)/(2*zz)),record=j,jump=jump)
   rows.append(row);print(row,flush=True);open(out,'w').write(json.dumps(dict(N=N.tolist(),dt=dt,nu=nu,eps=eps,R0=float(R0),rows=rows),separators=(',',':')))
  if jump:
   j+=1
   if j>=J:break
  a=rhs(u);b=rhs(u+dt*a/2);cc=rhs(u+dt*b/2);d=rhs(u+dt*cc);u=proj(u+dt*(a+2*b+2*cc+d)/6)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--N',nargs=3,type=int,default=[18,128,18]);p.add_argument('--dt',type=float,default=.01);p.add_argument('--nu',type=float,default=1e-5);p.add_argument('--eps',type=float,default=.002);p.add_argument('--J',type=int,default=5);p.add_argument('--T',type=float,default=9);p.add_argument('--out',required=True);a=p.parse_args();run(a.N,a.dt,a.nu,a.eps,a.J,a.T,a.out)
