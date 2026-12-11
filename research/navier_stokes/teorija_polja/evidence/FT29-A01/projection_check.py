"""Finite Galerkin material beta: padded, independent projection-residual check."""
import numpy as np
import json
from scipy.fft import fftn, ifftn

def audit(n,nu,case):
    m=2*n
    k=np.fft.fftfreq(m,1/m)
    K=np.array(np.meshgrid(k,k,k,indexing='ij')); K2=np.sum(K*K,axis=0); safe=np.where(K2==0,1,K2)
    Q=np.max(abs(K),axis=0)<n/3
    def ft(x):return fftn(x,axes=(-3,-2,-1))/m**3
    def inv(x):return (ifftn(x,axes=(-3,-2,-1))*m**3).real
    def proj(a):return (a-K*np.sum(K*a,axis=0)/safe)*Q
    def grad(a):return 1j*a[:,None]*K[None]
    def curl(a):return 1j*np.cross(K,a,axisa=0,axisb=0,axisc=0)
    def hess(a):return -a[:,None,None]*K[None,:,None]*K[None,None,:]
    def mv(a,b):return np.einsum('ij...,j...->i...',a,b)
    def dot(a,b):return np.sum(a*b,axis=0)
    def adv(a,b):return mv(inv(grad(b)),inv(a))
    def rhs(a):return -proj(ft(adv(a,a)))-nu*K2*a
    x,y,z=np.meshgrid(*(np.arange(m)*2*np.pi/m,)*3,indexing='ij')
    if case=='abc':
        u=proj(ft(np.array([np.sin(z)+np.cos(y),np.sin(x)+np.cos(z),np.sin(y)+np.cos(x)])))
    elif case=='tg':
        u=proj(ft(np.array([np.sin(x)*np.cos(y)*np.cos(z),-np.cos(x)*np.sin(y)*np.cos(z),np.zeros_like(x)])))
        for _ in range(10):
            dt=.01; a=rhs(u); b=rhs(u+dt*a/2); c=rhs(u+dt*b/2); d=rhs(u+dt*c); u=proj(u+dt*(a+2*b+2*c+d)/6)
    else:
        rng=np.random.default_rng(42);u=proj(ft(rng.standard_normal((3,m,m,m))));u[:,0,0,0]=0
    u=u/np.sqrt(np.sum(abs(u)**2)) if case!='tg' else u
    v=rhs(u); w=-proj(ft(adv(v,u)+adv(u,v)))-nu*K2*v
    ad=ft(adv(u,u)); adt=ft(adv(v,u)+adv(u,v))
    # Products on the padded grid contain the discarded modes without aliasing.
    fh=(1-Q)*ad; fth=(1-Q)*adt
    gh=curl(fh); gth=curl(fth)
    p=1j*np.sum(K*ad,axis=0)/safe*Q
    HP=inv(-K[:,None]*K[None,:]*p)
    A=inv(grad(u)); H=inv(hess(u)); om=curl(u); o=inv(om); G=inv(grad(om)); HO=inv(hess(om)); U=inv(u)
    l=inv(-K2*om); la=inv(-K2*grad(u)); lu=inv(-K2*u); l2=inv(K2*K2*om)
    b0=mv(A,o)+nu*l
    c0=-mv(HP,o)+nu*(2*mv(la,o)+2*mv(A,l)+2*np.einsum('ijk...,jk...->i...',H,G)-mv(G,lu)-2*np.einsum('jk...,ijk...->i...',A,HO)+nu*l2)
    g=inv(gh); corr=mv(inv(grad(fh)),o)+mv(A,g)+nu*inv(-K2*gh)+inv(gth)+mv(inv(grad(gh)),U)
    b=b0+g; c=c0+corr
    # Independent material chain rule from the actual finite ODE, no residual insertion.
    ot=curl(v); bd=inv(ot)+mv(G,U)
    cd=inv(curl(w))+2*mv(inv(grad(ot)),U)+mv(G,inv(v)+mv(A,U))+np.einsum('ijk...,j...,k...->i...',HO,U,U)
    q2=dot(o,o); good=q2>=.2**2; q=np.where(good,q2,1.)
    def rate(b,c):return (dot(b,b)+dot(o,c))/q-2*(dot(o,b)/q)**2
    raw=rate(b0,c0); corrected=rate(b,c); direct=rate(bd,cd)
    scale=max(1.,float(np.max(abs(direct[good])))); err=float(np.max(abs(corrected[good]-direct[good])))
    norm=lambda a: np.sqrt(dot(a,a))
    bound=norm(corr)/np.sqrt(q)+(2*norm(b0)*norm(g)+dot(g,g))/q
    excess=float(np.max((abs(corrected-raw)-bound)[good]))
    beta_excess=float(np.max((abs(dot(o,b)/q-dot(o,b0)/q)-norm(g)/np.sqrt(q))[good]))
    assert excess<=1e-10*scale and beta_excess<=1e-10*scale
    result=dict(n=n,nu=nu,case=case,count=int(good.sum()),raw_defect=float(np.max(abs(raw[good]-direct[good]))),corrected_defect=err,relative=err/scale,force_max=float(np.max(abs(inv(fh)))),b_defect=float(np.max(abs(b-bd))),c_defect=float(np.max(abs(c-cd))),pressure_max=float(np.max(abs(dot(o,mv(HP,o))[good]/q[good]))))
    result.update(bound_max=float(np.max(bound[good])),bound_excess=excess,beta_bound_excess=beta_excess)
    assert good.any() and result['relative']<2e-10 and result['b_defect']<1e-8 and result['c_defect']<1e-7
    if case=='abc':assert result['pressure_max']>.1 and result['force_max']<1e-12
    if case=='random':assert result['raw_defect']>.1
    return result
if __name__=='__main__':
    results=[audit(n,nu,c) for n,nu,c in [(12,.02,'abc'),(16,.02,'tg'),(12,.08,'random'),(16,.08,'random')]]
    print(json.dumps(results,indent=2))
