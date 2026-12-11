"""Periodic 3D dealiased Fourier-Galerkin RK4, no continuum certification."""
import numpy as np,sys,json,math
N=int(sys.argv[1]); dt=float(sys.argv[2]); a=float(sys.argv[3]); nu=float(sys.argv[4]); T=float(sys.argv[5]); B=float(sys.argv[6]); output=sys.argv[7]
nstep=round(T/dt); assert abs(nstep*dt-T)<1e-12
k0=np.fft.fftfreq(N)*N
k=np.array(np.meshgrid(*([k0*2*np.pi/B]*3),indexing='ij'))
k2=np.sum(k*k,axis=0); kn=np.sqrt(k2); inv=np.zeros_like(k2);np.divide(1,k2,out=inv,where=k2!=0)
mask=np.all(np.abs(np.array(np.meshgrid(k0,k0,k0,indexing='ij')))<N/3,axis=0)
def P(v): return (v-k*(np.sum(k*v,axis=0)*inv))*mask
def cross(v,w):return np.array([v[1]*w[2]-v[2]*w[1],v[2]*w[0]-v[0]*w[2],v[0]*w[1]-v[1]*w[0]])
def rhs(v):
    u=np.fft.ifftn(v,axes=(1,2,3)).real
    w=np.fft.ifftn(1j*cross(k,v),axes=(1,2,3)).real
    return P(np.fft.fftn(cross(u,w),axes=(1,2,3)))-nu*k2*v
v=P(1j*a*(2*np.pi)**1.5/B**3*N**3*np.exp(-k2/2)*np.array([k[1],-k[0],np.zeros_like(k2)]));v0=v.copy()
# optional nonsymmetric perturbation: curl of e_x Gaussian, offset center, width .7
pa=float(sys.argv[8]) if len(sys.argv)>8 else 0.
if pa:
    sigma=.7; center=(.9,-.6,.4)
    phase=np.exp(-1j*sum(k[i]*center[i] for i in range(3)))
    v=P(v+1j*pa*(2*np.pi)**1.5*sigma**3/B**3*N**3*np.exp(-sigma*sigma*k2/2)*phase*np.array([np.zeros_like(k2),k[2],-k[1]]))
delta=.01; c=1-delta; h=3*math.pi-1
def capacity(x):return 6*((c+c/h)/h*math.log1p(h*x/c)-x/h)
def ref_cap(t):
    budget=(a/nu)**2*(1-(1+2*nu*t)**-3)/6+capacity(.01 if pa else 0.)
    if budget>=capacity(c):return None
    lo,hi=0,c
    for _ in range(60):
        m=(lo+hi)/2
        if capacity(m)<budget:lo=m
        else:hi=m
    return nu*hi
rows=[]; lastD=0.; J=0.; lastt=0.; max_div=0.; max_tail=0.
for j in range(nstep+1):
    t=j*dt; p=v0*np.exp(-nu*k2*t); e=v-p; mag=np.sqrt(np.sum(np.abs(e)**2,axis=0))/N**3
    X=float(np.sum(mag[kn>0]/kn[kn>0])); D=float(np.sum(kn*mag));
    if j:J+=(t-lastt)*(D+lastD)/2
    lastD,lastt=D,t
    div=float(np.max(np.abs(np.sum(k*v,axis=0)))/N**3);max_div=max(max_div,div)
    modal=np.sum(abs(v)**2,axis=0);tail=float(modal[(kn>=(N/3-2)*2*np.pi/B)&mask].sum()/max(modal.sum(),1e-300));max_tail=max(max_tail,tail)
    energy=float(modal.sum()*B**3/(2*N**6)); enstrophy=float((k2*modal).sum()*B**3/(2*N**6)); env=ref_cap(t)
    rows.append(dict(t=t,X=X,D=D,J=J,energy=energy,enstrophy=enstrophy,div=div,tail=tail,R3_envelope=env))
    if j==nstep: break
    k1=rhs(v); k2r=rhs(v+dt*k1/2); k3=rhs(v+dt*k2r/2); k4=rhs(v+dt*k3);v=P(v+dt/6*(k1+2*k2r+2*k3+k4))
res=dict(perturbation=pa,N=N,dt=dt,a=a,nu=nu,T=T,B=B,rows=rows,max_div=max_div,max_tail=max_tail,scope='periodic Galerkin control only, R3 envelope not a periodic PDE theorem; no interval time or spatial error bound')
json.dump(res,open(output,'w'),indent=2); print(N,dt,a,nu,rows[-1], 'max_div',max_div,'max_tail',max_tail,flush=True)
