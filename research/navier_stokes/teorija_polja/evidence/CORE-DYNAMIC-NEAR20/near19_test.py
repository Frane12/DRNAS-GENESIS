import numpy as np
from scipy import fft
import json,sys
n=int(sys.argv[1]) if len(sys.argv)>1 else 24
K=4; nu=.005
k=np.array(np.meshgrid(fft.fftfreq(n,1/n),fft.fftfreq(n,1/n),fft.rfftfreq(n,1/n),indexing='ij')); k2=np.sum(k*k,axis=0); rad=np.sqrt(k2); inv=np.divide(1,k2,out=np.zeros_like(k2),where=k2!=0); mask=np.max(abs(k),axis=0)<n/3
wt=np.ones(n//2+1);wt[1:-1]=2
F=lambda x:fft.rfftn(x,axes=(-3,-2,-1),workers=1)/n**3
I=lambda x:fft.irfftn(x,s=(n,n,n),axes=(-3,-2,-1),workers=1)*n**3
ip=lambda a,b:float(np.sum((a.conj()*b).real*wt))
cross=lambda a,b:np.cross(a,b,axisa=0,axisb=0,axisc=0)
def proj(a):return (a-k*np.sum(k*a,axis=0)*inv)*mask
def N(a):return proj(F(cross(I(a),I(1j*cross(k,a)))))
def rhs(a):return N(a)-nu*k2*a
V=rad>=K/2; W=np.clip((k2-K*K)/(3*K*K),0,1)
x,y,z=np.meshgrid(*([np.arange(n)*2*np.pi/n]*3),indexing='ij'); zeros=np.zeros_like(x)
v=np.array([1.2*np.sin(3*y),zeros,1.6*np.cos(3*x+2*y)]);rng=np.random.default_rng(17)
for p in [(1,0,1),(2,1,1),(1,3,2),(4,1,2),(2,2,3),(1,1,0)]:
 p=np.array(p); a=rng.normal(size=3); a-=p*np.dot(p,a)/np.dot(p,p); a/=np.linalg.norm(a);v+=.03*a[:,None,None,None]*np.cos(p[0]*x+p[1]*y+p[2]*z+rng.uniform(0,2*np.pi))
v[2]-=.7*np.cos(3*x+5*y);u=proj(F(v)); hi=u*(W>0);lo=u-hi;w=W-V/16;u=lo+np.sqrt(-ip(lo,w*lo)/ip(hi,w*hi))*hi;u/=np.sqrt(ip(u,u)/2)
def diag(u):
 b=V*u;a=u-b; B=ip(b,b)/2;q=ip(u,W*u)/(2*B);g=(W-q*V)*u; var=ip(g,g)/(2*B); nb=N(b);na=N(a); nt=N(u); nc=nt-nb-na
 A=ip(g,nb)/B; C=ip(g,nc)/B; L=ip(g,na)/B;D=nu*ip(g,k2*u)/B;qd=ip(g,nt-nu*k2*u)/B
 E=ip(u,u)/2; ed=-nu*ip(u,k2*u); gap=-ed-nu*K*K/2*B*(1+15*q)
 return dict(E=E,B=B,q=q,A=A,C=C,L=L,D=D,qd=qd,err=qd-(A+C+L-D),gap=gap,var=var)
base=diag(u);alpha_crit=base['D']/(base['A']+base['C']+base['L'])
print('BASE',json.dumps(base),'crit',alpha_crit,flush=True)
# same shape amplitude scaling, integrate actual full projected NS
out=[]
for alpha in [alpha_crit/2,alpha_crit,alpha_crit*2,1.,2.]:
 f=u*alpha; d0=diag(f); dt=.01; steps=30; rows=[d0]
 for j in range(steps):
  a=rhs(f); b=rhs(f+dt*a/2);c=rhs(f+dt*b/2);d=rhs(f+dt*c);f=proj(f+dt*(a+2*b+2*c+d)/6)
  rows.append(diag(f))
 out.append(dict(alpha=alpha,E0=d0['E'],q0=d0['q'],qd0=d0['qd'],pred=alpha*(base['A']+base['C']+base['L'])-base['D'],qT=rows[-1]['q'],ET=rows[-1]['E'],min_gap=min(r['gap'] for r in rows),maxerr=max(abs(r['err']) for r in rows)))
print('RUNS',json.dumps(out),flush=True)
# low a, high b: construct explicit low-low donation in reservoir and high energy in independent mode
p=x+y;r=x+z; s=2*x+y+z
low=proj(F(np.array([zeros,np.cos(r),np.cos(p)])))
# choose b along low-low forcing at s, plus high mode; use projection of nonlinear term at s
nl=N(low); select=(abs(k[0])==2)&(abs(k[1])==1)&(abs(k[2])==1)&(k[0]*k[1]>0)&(k[0]*k[2]>0)
b1=nl*select; b1/=np.sqrt(ip(b1,b1)/2)
b2=proj(F(np.array([zeros,np.cos(5*x),zeros])));b2/=np.sqrt(ip(b2,b2)/2)
b=(b1+b2)/np.sqrt(2); d=diag(low+b);print('MIXBASE',json.dumps(d),flush=True)
for sign in [1,-1]:
 for alpha in [1.,.1,.01,.001]:
  dd=diag(low+sign*alpha*b); print('MIX',json.dumps(dict(sign=sign,alpha=alpha,**dd)),flush=True)
