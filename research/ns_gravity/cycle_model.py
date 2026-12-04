import numpy as np
from scipy.fft import rfftn,irfftn,fftfreq,rfftfreq
import json,sys,time
from pathlib import Path

def interp(f,p):
    N=f.shape[-1]; x=(p%(2*np.pi))*N/(2*np.pi); base=np.floor(x).astype(int); t=x-base
    weights=np.stack([-t*(t-1)*(t-2)/6,(t+1)*(t-1)*(t-2)/2,-(t+1)*t*(t-2)/2,(t+1)*t*(t-1)/6],axis=2)
    ix=(base[:,:,None]+np.arange(-1,3))%N
    block=f[...,ix[:,0,:,None,None],ix[:,1,None,:,None],ix[:,2,None,None,:]]
    return np.einsum('...pijk,pi,pj,pk->p...',block,weights[:,0],weights[:,1],weights[:,2],optimize=True)

def analytic_w(p):
    x,y,z=p.T; return np.stack([-np.cos(x)*np.sin(y)*np.sin(z),-np.sin(x)*np.cos(y)*np.sin(z),2*np.sin(x)*np.sin(y)*np.cos(z)],axis=1)

def initial_pairs():
    rng=np.random.default_rng(1401); a=[];b=[]
    while len(a)<64:
        X=rng.uniform(0,2*np.pi,(1,3));d=rng.normal(size=(1,3));Y=X+.4*d/np.linalg.norm(d)
        w=analytic_w(X)[0];v=analytic_w(Y)[0];m=np.linalg.norm(w);n=np.linalg.norm(v)
        if m>1.05 and n>.5 and .15<abs(w@v/(m*n))<.98:a.append(X[0]);b.append(Y[0])
    return np.array(a+b)

def run(N,dt,T=10,nu=.01):
    x=np.arange(N)*2*np.pi/N;X,Y,Z=np.meshgrid(x,x,x,indexing='ij',sparse=True)
    k=np.array(np.broadcast_arrays((fftfreq(N)*N)[:,None,None],(fftfreq(N)*N)[None,:,None],(rfftfreq(N)*N)[None,None,:]));k2=(k*k).sum(0);safe=np.where(k2==0,1,k2);mask=np.max(abs(k),axis=0)<N/3
    weight=np.ones(N//2+1);weight[1:-1]=2;weight=weight[None,None,:]/N**6
    fft=lambda a:rfftn(a,axes=(-3,-2,-1),workers=1);ifft=lambda a:irfftn(a,s=(N,N,N),axes=(-3,-2,-1),workers=1)
    def cross(a,b):return np.stack([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
    def proj(a):return (a-k*np.sum(k*a,axis=0)/safe)*mask
    def curl(a):return 1j*cross(k,a)
    def rhs(a,p):
        u=ifft(a);o=ifft(curl(a));nl=proj(fft(cross(u,o)))
        return nl-nu*k2*a,interp(u,p)
    a=proj(fft(np.stack([np.sin(X)*np.cos(Y)*np.cos(Z),-np.cos(X)*np.sin(Y)*np.cos(Z),np.zeros((N,N,N))])));p=initial_pairs()
    def metrics(a,p,t):
        oh=curl(a);w=ifft(oh);u=ifft(a);A=np.stack([ifft(1j*k[j]*a) for j in range(3)],axis=1);S=(A+A.swapaxes(0,1))/2
        source=-np.einsum('ijxyz,jixyz->xyz',A,A); ph=-fft(source)*mask/safe;ph[0,0,0]=0
        H=np.stack([np.stack([ifft(-k[i]*k[j]*ph) for j in range(3)]) for i in range(3)])
        wi=interp(w,p);si=interp(S,p);hi=interp(H,p);lwi=interp(ifft(-k2*oh),p);lsi=interp(np.stack([ifft(-k2*1j*k[j]*a) for j in range(3)],axis=1),p)
        lsi=(lsi+lsi.swapaxes(1,2))/2
        W=np.linalg.norm(wi,axis=1);n=wi/np.maximum(W[:,None],1e-30);sn=np.einsum('pij,pj->pi',si,n);alpha=np.sum(n*sn,axis=1);turn=np.sum((sn-alpha[:,None]*n)**2,axis=1);pr=-np.einsum('pi,pij,pj->p',n,hi,n);visW=nu*np.sum(n*lwi,axis=1)/W;visA=nu*(np.einsum('pi,pij,pj->p',n,lsi,n)+2*np.sum((sn-alpha[:,None]*n)*lwi,axis=1)/W)
        d=p[64:]-p[:64];d=(d+np.pi)%(2*np.pi)-np.pi;r=np.linalg.norm(d,axis=1);q=np.abs(np.sum(n[:64]*n[64:],axis=1));theta=np.arccos(np.clip(q,0,1));G=np.tan(theta/2)/np.sqrt(r)
        P=np.einsum('ixyz,ijxyz,jxyz->',w,S,w)/N**3;D=nu*np.sum(k2*np.sum(abs(oh)**2,axis=0)*weight);E=.5*np.sum(np.sum(abs(a)**2,axis=0)*weight);Z=.5*np.sum(np.sum(abs(oh)**2,axis=0)*weight)
        pair=dict(W=W[:64].tolist(),alpha=alpha[:64].tolist(),pressure=pr[:64].tolist(),turn=turn[:64].tolist(),visc_alpha=visA[:64].tolist(),net_alpha=(-alpha**2+turn+pr+visA)[:64].tolist(),visc_W=visW[:64].tolist(),net_W=(alpha+visW)[:64].tolist(),r=r.tolist(),theta=theta.tolist(),geometry=G.tolist(),target=p[:64].tolist(),source=p[64:].tolist())
        return dict(t=t,E=E,Z=Z,P=P,D=D,pairs=pair)
    rows=[metrics(a,p,0.)];nsteps=round(T/dt);dt=T/nsteps;stride=round(.2/dt)
    for i in range(1,nsteps+1):
        b,x=rhs(a,p);c,y=rhs(a+dt*b/2,p+dt*x/2);d,z=rhs(a+dt*c/2,p+dt*y/2);e,v=rhs(a+dt*d,p+dt*z);a=proj(a+dt*(b+2*c+2*d+e)/6);p=p+dt*(x+2*y+2*z+v)/6
        if i%stride==0 or i==nsteps:rows.append(metrics(a,p,i*dt))
    return dict(N=N,dt=dt,nu=nu,rows=rows,initial_pairs=initial_pairs().tolist())
if __name__=='__main__':
    N=int(sys.argv[1]);dt=float(sys.argv[2]);start=time.time();r=run(N,dt,T=float(sys.argv[3]) if len(sys.argv)>3 else 10);Path(__file__).with_name(f'cycle{N}.json').write_text(json.dumps(r));print(N,'seconds',time.time()-start,flush=True)
