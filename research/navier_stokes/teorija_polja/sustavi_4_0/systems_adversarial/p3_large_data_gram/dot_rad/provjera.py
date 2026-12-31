"""DOT pressure reduction. Symbolic constants and a periodic kinematic test.
No claim of a numerical Navier-Stokes solution or continuum certification.
"""
import json
from pathlib import Path
import numpy as np
import sympy as sp

def angular_form():
    a, e, f, u, v, s, t, z, lam = sp.symbols("a e f u v s t z lam", real=True)
    M = sp.Matrix([[s,t],[z,-a-s]])
    A = sp.Matrix([[a,e,f],[u,s,t],[v,z,-a-s]])
    eye = sp.eye(2)
    sym = (M + M.T)/2
    skew = (M - M.T)/2
    sq = lambda m: sum(x*x for x in m)
    # p=3: D3 + (5/9) times the integrated zero term.
    balance = sq(A)+a*a+e*e+f*f+sp.Rational(5,9)*(sp.trace(A*A)+a*a+e*u+f*v)
    rest = (140*a*a+47*(e*e+f*f))/36+(u+5*e/6)**2+(v+5*f/6)**2
    rest += (14*sq(sym+a*eye/2)+4*sq(skew))/9
    assert sp.expand(balance-rest)==0
    null = sp.trace(A*A)+2*(a*a+e*u+f*v)
    exact = sq(A)+2*(a*a+e*e+f*f)+lam*null
    estimate = sp.Rational(7,2)*(1+lam)*a*a+(1-4*lam**2/3)*(u*u+v*v)
    extra = 3*((e+2*lam*u/3)**2+(f+2*lam*v/3)**2)
    extra += (1+lam)*sq(sym+a*eye/2)+(1-lam)*sq(skew)
    assert sp.expand(exact-estimate-extra)==0
    return True


def constants():
    x = sp.symbols("x", real=True)
    z = (36-47*x)/93
    m = sp.sqrt(1-2*x+sp.Rational(7, 2)*z)+4*sp.sqrt(2*z)
    x0 = sp.Rational(9, 35)
    assert z.subs(x,x0)==x0
    slope = (m+6*x*m.diff(x)).subs(x,x0)
    assert slope < 0
    # Symmetric tensors, orthonormal off-diagonal matrices.
    basis = []
    for i in range(3):
        for j in range(i,3):
            A = sp.zeros(3)
            A[i,j] = A[j,i] = 1 if i==j else 1/sp.sqrt(2)
            basis.append(A)
    assert sum((A*A.T for A in basis),sp.zeros(3)) == 2*sp.eye(3)
    K = sp.sqrt(x0)*m.subs(x,x0)**3/(3*sp.sqrt(3)*sp.pi**2)
    assert K.subs(sp.pi,sp.Rational(314159,100000)) < sp.Rational(655,1000)
    assert sp.Rational(3,4)/K.subs(sp.pi,sp.Rational(314159,100000))**2 > sp.Rational(1749,1000)
    # Equations (11)-(13). Constants in the comparison and the sum.
    sigma=sp.Rational(9,10)
    decay=1-sp.Rational(655,1000)/sigma**2
    assert decay > sp.Rational(1,6)
    # From D3 >= R/4 and s <= 2R, s^2/B4 <= (256/3)(2e_n+err).
    assert sp.Rational(4,3)*4*4*2*2 == sp.Rational(256,3)
    # Check the exponents in the moving filter estimate (9).
    assert 2*sp.Rational(9,10)<2 and 4*sp.Rational(1,2)-sp.Rational(9,30)<2
    # D3 to D4. Here x is |grad r|^2/|grad u|^2.
    assert sp.expand(4*(1+2*x)-3*(1+x)**2-(1-x)*(1+3*x))==0
    # Check constants in the anisotropic cell estimate.
    assert 3*16*(56*sp.sqrt(3)+224)<16000
    return dict(K=float(K),p3=float(1/K),p4_energy=float(3/(4*K**2)),right_sign=float(slope),decay_lower=float(decay))


def time_mask():
    # (14) deterministic scalar checks. Only the pointwise upper bounds,
    # j4(T)=0 and discrete summation by parts are used here.
    t=np.linspace(0,1,3073)
    tau=4.
    theta=.5
    D=1+t
    G=4+3*np.cos(17*t)
    g=.55+.47*np.sin(21*t)
    h=.6+.3*np.sin(10*t)
    j=np.minimum(np.sqrt(G)*h,np.sqrt(D*g))*np.sin(29*t)
    j[-1]=0.
    gate=((G>tau)&(g>theta**2*D))[:-1]
    direct=np.mean(gate*j[:-1])
    primitive=np.cumsum(gate)/(len(t)-1)
    by_parts=-np.dot(primitive,np.diff(j))
    assert abs(direct-by_parts)<1.e-12
    assert gate.any() and (~gate).any() and abs(direct)>1.e-5
    assert abs(j[:-1].mean()-direct)<=np.sqrt(tau)*h[:-1].mean()+theta*D[:-1].mean()
    return dict(direct=float(direct),by_parts=float(by_parts),scalar_identity_only=True)


def run(n,nt):
    # Test the pressure at actual samples of a smooth divergence-free field.
    # Kinematic test only. Period = 2*pi. Each vector array has shape t,x,y,z,3.
    t=(np.arange(nt)+.5)[:,None,None,None]*2/nt
    x,y,z=np.mgrid[0:n,0:n,0:n]*(2*np.pi/n)
    v=np.stack([np.sin(y)+.55*np.cos(z+2*t)+.3*np.sin(y+z),
                .7*np.cos(z)+np.sin(x+t)+.24*np.cos(z+x),
                .82*np.cos(x-2*t)+.45*np.sin(y)+.4*np.sin(x+y)],axis=-1)
    ax=(1,2,3)
    k=np.stack(np.meshgrid(*([np.fft.fftfreq(n)*n]*3),indexing='ij'),axis=-1)
    k[k==-n/2]=0
    k2=(k*k).sum(-1,keepdims=True)
    def ft(a):return np.fft.fftn(a,axes=ax)
    def inv(a):return np.fft.ifftn(a,axes=ax).real
    def gradproj(f):
        return k*((k*f).sum(-1,keepdims=True)/np.maximum(k2,1))
    def dot(f,g):return (f*g).sum(-1).mean()*2
    vhat=ft(v)
    assert np.abs((vhat*k).sum(-1)).max()<1.e-7
    c=np.zeros_like(v)
    B4=0.
    for i in range(3):
        di=inv(1j*k[...,i:i+1]*vhat)
        c+=v[...,i:i+1]*di
        B4+=2*np.mean(np.sum(v*v,axis=-1)*np.sum(di*di,axis=-1)+2*np.sum(v*di,axis=-1)**2)

    b=-inv(gradproj(ft(c)))
    def space(f):return inv(np.exp(-.4**2*k2)*ft(f))
    def high(f):
        h=f-space(f)
        return h-h.mean(axis=0,keepdims=True)
    beta=high(b)
    r=np.linalg.norm(v,axis=-1,keepdims=True)
    q=r**2*v
    M=.5
    def chi(a):return np.clip(2-a,0,1)
    qlo=q*chi(r/M)
    qsum=qlo.copy()
    Z=0.
    area=0.
    obs=np.zeros_like(v)
    j=0
    while M*2**j < r.max():
        m=M*2**j
        probe=q*(chi(r/(2*m))-chi(r/m))
        qsum+=probe
        bt=max(1,(nt//2)//4**j)
        bx=max(1,(n//2)//2**j)
        def avg(f):
            view=f.reshape(nt//bt,bt,n//bx,bx,n//bx,bx,n//bx,bx,-1)
            p=view.mean(axis=(1,3,5,7),keepdims=True)
            return np.broadcast_to(p,view.shape).reshape(f.shape)
        full=avg(((r>m)&(r<4*m)).astype(float))>=.5
        a=avg(probe)*full
        avgb=avg(beta)
        Z-=dot(a,avgb)
        area+=float(full.mean())
        obs+=a
        j+=1
    assert np.max(np.abs(qsum-q)) < 1.e-12
    # Exact summation by parts. The primitive vanishes at both ends.
    ph=obs-obs.mean(axis=0,keepdims=True)
    curve=b-space(b)
    primitive=ph.cumsum(axis=0)[:-1]
    jerk=float((primitive*np.diff(curve,axis=0)).sum()/nt/n**3*2)
    assert abs(jerk-Z)<2.e-12 and abs(-dot(obs,beta)-Z)<2.e-12
    Y=inv(gradproj(ft(high(obs))))
    assert abs(dot(c,Y)-Z)<2.e-12
    # Exact null probes: gradient in velocity of polynomial potentials.
    null=np.stack([v,q,v**3,v**5],axis=1)
    angular=0.
    gram=0.
    worst=0.
    for a,d,y0,vel in zip(null,c,Y,v):
        A=a.reshape(len(a),-1)
        alpha=np.linalg.lstsq(A.T,y0.ravel(),rcond=1.e-11)[0]
        worst=max(worst,float(np.max(abs(A@d.ravel()))/n**3))
        res=(y0.ravel()-A.T@alpha).reshape(y0.shape)
        norms=np.linalg.norm(vel,axis=-1,keepdims=True)
        directions=vel/np.where(norms>0,norms,1.)
        para=np.sum((np.sum(res*directions,axis=-1))**2)
        perp=np.sum(res**2)-para
        angular+=min(2/(7*(1+l))*para+3/(3-4*l*l)*perp for l in (0.,.1,.2,.4,.6,.75))*2/nt/n**3
        gram+=float(np.sum(res**2))*2/nt/n**3
    assert worst<1.e-10 and Z**2<=dot(c,c)*gram+1.e-12
    assert 0<angular<=gram+1e-12 and Z**2<=B4*angular+1e-12
    work=-dot(q,b)
    parts=(-dot(qlo,b),-dot(q-qlo,b-beta),-dot(q-qlo-obs,beta),Z)
    assert abs(sum(parts)-work)<2.e-12
    assert abs(Z)>1.e-7
    return dict(n=n,nt=nt,total=float(work),parts=list(map(float,parts)),jerk=jerk,
                null_error=worst,B4=float(B4),angular_trial=float(angular),gram=gram,c2=float(dot(c,c)),mean_occupancy_sum=area)

if __name__=="__main__":
    result=dict(angular=angular_form(), constants=constants(),time_mask=time_mask(),tests=[run(16,16),run(32,32)])
    print(json.dumps(result,indent=2))
    Path(__file__).with_name("kontrole.json").write_text(json.dumps(result,indent=2)+"\n")
