import numpy as np, json, sys
from pathlib import Path
from scipy.fft import fftn, ifftn
axes=(0,1,2)
def fft(x): return fftn(x,axes=axes,norm='forward',workers=1)
def ifft(x): return ifftn(x,axes=axes,norm='forward',workers=1).real
def ip(a,b): return float(np.vdot(a.ravel(),b.ravel()).real)
class Grid:
    def __init__(self,n):
        self.n=n; k=np.rint(np.fft.fftfreq(n)*n).astype(int)
        self.k=np.stack(np.meshgrid(k,k,k,indexing='ij'),axis=-1)
        self.s=np.sum(self.k**2,axis=-1); self.inv=np.divide(1.,self.s,out=np.zeros_like(self.s,dtype=float),where=self.s>0)
        self.mask=(3*np.max(abs(self.k),axis=-1)<n)&(self.s>0)
    def proj(self,a):
        a=a-self.k*(np.sum(self.k*a,axis=-1)*self.inv)[...,None];a[0,0,0]=0;return a
    def curl(self,a):return 1j*np.cross(self.k,a)
    def A(self,a):return self.s[...,None]*a
    def N(self,a):return self.proj(fft(np.cross(ifft(a),ifft(self.curl(a)))))
    def rhs(self,a,nu):return self.N(a)*self.mask[...,None]-nu*self.A(a)
    def rk(self,a,nu,dt):
        x=self.rhs(a,nu);y=self.rhs(a+dt*x/2,nu);z=self.rhs(a+dt*y/2,nu);w=self.rhs(a+dt*z,nu)
        return (a+dt*(x+2*y+2*z+w)/6)*self.mask[...,None]
    def pad(self,a,g):
        k=np.rint(np.fft.fftfreq(self.n)*self.n).astype(int); ix=k%g.n
        out=np.zeros((g.n,g.n,g.n,3),complex);out[np.ix_(ix,ix,ix)]=a; return out
    def strain_gradient(self,a):
        S=np.empty(a.shape[:-1]+(3,3))
        for i in range(3):
            for j in range(i,3):S[...,i,j]=S[...,j,i]=ifft(.5j*(self.k[...,j]*a[...,i]+self.k[...,i]*a[...,j]))
        SS=S@S; G=np.zeros_like(a)
        for i in range(3):
            for j in range(3):G[...,i]+=4j*self.k[...,j]*fft(SS[...,i,j])
        return self.proj(G)
def init(g,seed):
    rng=np.random.default_rng(seed);a=np.zeros((g.n,g.n,g.n,3),complex);ks=set()
    while len(ks)<12:
        k=tuple(rng.integers(-3,4,3))
        if k==(0,0,0) or tuple(-np.array(k)) in ks or k in ks:continue
        ks.add(k);v=rng.normal(size=3)+1j*rng.normal(size=3);v-=np.array(k)*np.dot(k,v)/np.dot(k,k)
        a[tuple(np.array(k)%g.n)]=v;a[tuple(-np.array(k)%g.n)]=v.conj()
    return a/np.sqrt(ip(a,a))
def diag(g,u,nu):
    # 2n padding includes full quadratic output of the retained cubic cutoff.
    p=Grid(2*g.n);v=g.pad(u,p);N=p.N(v);A=p.A(v);m=ip(v,v);E=m/2;rho=ip(v,A)/m;R=A-rho*v;D=nu*ip(R,R);P=ip(A,N);F=P-D
    e=np.sum(abs(v)**2,axis=-1); z=np.sum(v.conj()*N,axis=-1); active=e>0
    coef=np.divide(z,e,out=np.zeros_like(z),where=active)
    amp=coef.real[...,None]*v; phase=1j*coef.imag[...,None]*v
    birth=N*(~active)[...,None];pol=N-amp-phase-birth;visc=-nu*A
    parts=[amp,phase,pol,birth,visc];names=['amp','phase','polar','birth','visc']
    G=p.strain_gradient(v); B2=p.A(R)-rho*R
    pv=np.array([ip(G,h) for h in parts]);dv=np.array([2*nu*ip(B2,h) for h in parts]);fv=pv-dv
    rhs=N+visc
    DN=fft(np.cross(ifft(rhs),ifft(p.curl(v)))+np.cross(ifft(v),ifft(p.curl(rhs))))
    direct=ip(p.A(rhs),N)+ip(A,DN);dr=2*nu*ip(B2,rhs);fprime=direct-dr
    retain=g.pad(np.broadcast_to(g.mask[...,None],u.shape).astype(complex),p).real[...,0]>0
    outside=N*(~retain)[...,None]; fullcorr=ip(G,outside)-2*nu*ip(B2,outside)
    cap=ip(amp,amp)/(4*nu);sq=nu*ip(R-amp/(2*nu),R-amp/(2*nu));oldcap=ip(N,N)/(4*nu)
    return dict(E=E,rho=rho,P=P,D=D,F=F,Fprime=fprime,parts=dict(zip(names,map(float,fv))),Pparts=dict(zip(names,map(float,pv))),Dparts=dict(zip(names,map(float,dv))),instant_power=dict(zip(names,[ip(A,h) for h in parts])),energy_orthogonality=max(abs(ip(v,h)) for h in parts[1:4]),hidden_D=max(abs(x) for x in dv[1:4]),dp_defect=abs(sum(pv)-direct),f_defect=abs(sum(fv)-fprime),reconstruction=float(np.linalg.norm((sum(parts)-rhs).ravel())),orthogonality=max(abs(ip(parts[i],parts[j])) for i in range(4) for j in range(i)),outside_norm=np.sqrt(ip(outside,outside)),outside_Fprime=fullcorr,galerkin_Fprime=fprime-fullcorr,amplitude_capacity=cap,total_capacity=oldcap,square_defect=abs(F-(cap-sq)))
def run(n,seed,nu,dt,T=.04):
    g=Grid(n);u=init(g,seed);rows=[];steps=round(T/dt);stride=round(.02/dt)
    for i in range(steps+1):
        if i%stride==0:
            r=diag(g,u,nu);r['t']=i*dt;rows.append(r)
        if i<steps:u=g.rk(u,nu,dt)
    return dict(n=n,seed=seed,nu=nu,dt=dt,T=T,rows=rows)
if __name__=='__main__':
    cases=[]
    for seed,nu in [(49101,.02),(49102,.005),(49103,.01)]:
        for n,dt in [(24,.005),(32,.005),(32,.0025)]:
            r=run(n,seed,nu,dt);cases.append(r)
            print('CASE',seed,n,dt,[(x['t'],round(x['Fprime'],6),{k:round(v,6) for k,v in x['parts'].items()}) for x in r['rows']],flush=True)
    out=Path(sys.argv[1] if len(sys.argv)>1 else 'results.json');out.write_text(json.dumps(cases,indent=2,allow_nan=False))
