# Independent NEMESIS numerical diagnostic for exact p3 band balance. Python 3, NumPy, SciPy.
# Full periodic 2D3C NS: h=(sin y,sin x) times 2.2e^{-nu t}; theta solved in Fourier time.
# No singular path or R3 continuum certificate. P3 moment computed with normalized torus means.
import numpy as np
from scipy.integrate import simpson
import json
nu=.02
amp0=2.2
base_bands=[(-.1,1.05),(.8,2.2),(1.01,3.8),(-.1,4.2)]
bands=base_bands+[(2*a,2*b) for a,b in base_bands]
def run(N,dt,M,quadstep=.025):
    L=2*N+1; a=np.arange(-N,N+1); k,l=np.meshgrid(a,a,indexing='ij')
    q2=k*k+l*l
    def conv(w,t):
        p=np.pad(w,1,mode='constant')
        return amp0*np.exp(-nu*t)*.5*(k*(p[1:-1,:-2]-p[1:-1,2:])+l*(p[:-2,1:-1]-p[2:,1:-1]))
    def rhs(w,t):return -nu*q2*w-conv(w,t)
    w=np.zeros((L,L))
    for k0,l0,val in [(1,0,1.2),(0,1,1.6),(1,1,-1.7),(2,-1,.85),(3,2,-.55),(4,-1,.6)]:w[N+k0,N+l0]=w[N-k0,N-l0]=val/2
    x=2*np.pi*np.arange(M)/M; xx,yy=np.meshgrid(x,x,indexing='ij')
    sx,sy,cx,cy=np.sin(xx),np.sin(yy),np.cos(xx),np.cos(yy)
    def sample(w):
        p=np.zeros((M,M),complex); m=M//2;p[m-N:m+N+1,m-N:m+N+1]=w
        z=np.fft.ifft2(np.fft.ifftshift(p))*M*M
        assert np.max(np.abs(z.imag))<1e-12
        return z.real
    def diagnostics(w,t,lo,hi):
        p=(q2>lo**2 if lo>=0 else np.ones(q2.shape,bool)) & (q2<=hi**2)
        inc=lo<1<=hi; a=amp0*np.exp(-nu*t) if inc else 0
        v=w*p; advU=conv(w,t); advV=conv(v,t) if inc else np.zeros_like(w)
        d=p*rhs(w,t)
        rself=advV*(~p); rcross=p*(advV-advU)
        z,zx,zy,zt,r1,r2,zlap=[sample(c) for c in (v,1j*k*v,1j*l*v,d,rself,rcross,-q2*v)]
        vx=a*sy;vy=a*sx;r=np.sqrt(vx**2+vy**2+z**2)
        rx=np.divide(vy*a*cx+z*zx,r,out=np.zeros_like(r),where=r>0)
        ry=np.divide(vx*a*cy+z*zy,r,out=np.zeros_like(r),where=r>0)
        D=np.mean(r*(a*a*(cx*cx+cy*cy)+zx*zx+zy*zy+rx*rx+ry*ry))
        J=np.mean(r*(vx*a*a*sx*cy+vy*a*a*sy*cx))
        storage=np.mean(r*(-nu*(vx*vx+vy*vy)+z*zt))
        self_=np.mean(r*z*r1);cross=np.mean(r*z*r2)
        D_lap=-np.mean(r*(-(vx*vx+vy*vy)+z*zlap))
        return dict(L3=float(np.mean(r**3)/3),J3=float(J),nuD=float(nu*D),derivative=float(storage),selfOut=float(self_),cross=float(cross),nuDlap=float(nu*D_lap),residualLap=float(storage+nu*D_lap-J-self_-cross),residual=float(storage+nu*D-J-self_-cross))
    nsteps=round(1/dt);qstride=round(quadstep/dt);data=[[] for b in bands];ts=[]
    for step in range(nsteps+1):
        t=step*dt
        if step%qstride==0:
            ts.append(t)
            for i,(l_,h_) in enumerate(bands):data[i].append(diagnostics(w,t,l_,h_))
        if step<nsteps:
            k1=rhs(w,t);k2=rhs(w+dt*k1/2,t+dt/2);k3=rhs(w+dt*k2/2,t+dt/2);k4=rhs(w+dt*k3,t+dt);w+=dt*(k1+2*k2+2*k3+k4)/6
    moving=[]
    j=ts.index(.5)
    for i,band in enumerate(base_bands):
        a,b=data[i],data[i+len(base_bands)]
        jump=b[j]['L3']-a[j]['L3']
        delta=b[-1]['L3']-a[0]['L3']
        def transfer(key):
            return simpson([v[key] for v in a[:j+1]],x=ts[:j+1])+simpson([v[key] for v in b[j:]],x=ts[j:])
        J,D,H,C=[transfer(key) for key in ('J3','nuD','selfOut','cross')]
        moving.append(dict(oldBand=band,newBand=bands[i+len(base_bands)],switchTime=.5,jump=jump,deltaL3=delta,J3=J,nuD=D,selfOut=H,cross=C,nuDlap=transfer('nuDlap'),residualLap=delta+transfer('nuDlap')-J-H-C-jump,
                           errorIfJumpOmitted=delta+D-J-H-C,balancedResidual=delta+D-J-H-C-jump,
                           jumpAtEnd=b[-1]['L3']-a[-1]['L3']))
    result=[]
    for band,seq in zip(base_bands,data[:len(base_bands)]):
        def integral(key):return simpson([a[key] for a in seq],x=ts)
        delta=seq[-1]['L3']-seq[0]['L3'];J,D,H,C=[integral(key) for key in ('J3','nuD','selfOut','cross')]
        result.append(dict(band=band,start=seq[0],end=seq[-1],integrated=dict(deltaL3=delta,J3=J,nuD=D,selfOut=H,cross=C,balancedResidual=delta+D-J-H-C),maxInstantResidual=max(abs(a['residual']) for a in seq),maxInstantResidualLap=max(abs(a['residualLap']) for a in seq),maxTransferResidual=max(abs(a['selfOut']+a['cross']) for a in seq),signedSelfRange=[min(a['selfOut'] for a in seq),max(a['selfOut'] for a in seq)],signedCrossRange=[min(a['cross'] for a in seq),max(a['cross'] for a in seq)]))
    return dict(N=N,M=M,dt=dt,quadstep=quadstep,results=result,snapshots=len(ts),thetaFinalL2=float(np.linalg.norm(w)),moving=moving)
out=[run(12,.005,64,.05),run(16,.0025,128,.025),run(24,.00125,256,.0125)]
print(json.dumps(out,indent=2))
