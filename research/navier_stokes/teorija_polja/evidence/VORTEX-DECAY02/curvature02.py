"""Second material derivative at inversion centers. Hessian of the full instantaneous pressure."""
import sys,json
import numpy as np
from pathlib import Path
from scipy import fft
from lattice02 import Grid,cross,B
eta=1/80
def pressure(g,v,j,xi):
    # tr(A^2), padded for every output of the quadratic convolution, not just retained modes.
    lim=abs(g.L).max(axis=0)
    shape=tuple(2*fft.next_fast_len(2*int(d)+1,real=True) for d in lim)
    half=shape[:2]+(shape[-1]//2+1,)
    idx=np.ravel_multi_index(tuple(g.L.T),half,mode='wrap')
    def G(i,l):
        q=np.zeros(half,complex)
        q.ravel()[idx]=-v[i]*g.k[l]
        return fft.irfftn(q,s=shape,norm='forward',overwrite_x=True,workers=1)
    src=sum(G(i,i)**2 for i in range(3))
    for i in range(3):
        for l in range(i):src+=2*G(i,l)*G(l,i)
    h=fft.rfftn(src,norm='forward',workers=1)
    assert abs(h[0,0,0])<1e-8 and np.max(np.abs(h.imag))<1e-8
    a,b,c=np.ix_(np.rint(fft.fftfreq(shape[0],1/shape[0])),np.rint(fft.fftfreq(shape[1],1/shape[1])),np.arange(half[2]))
    k2=(7*b+5*c)**2+(3*a+5*c)**2+(2*a)**2
    k2[0,0,0]=1.
    d=B@xi
    ratio=(a*d[0]+b*d[1]+c*d[2])**2/k2
    weight=np.where(c==0,1.,2.)
    from lattice02 import corners
    p=corners[j]
    return -float(np.sum(h.real*ratio*weight*(1.-2*((p[0]*a+p[1]*b+p[2]*c)%2))))
def second(g,v,d):
    # rhs is quadratic + linear. The symmetric difference is the exact Jacobian action in real arithmetic.
    h=.0625
    dd=(g.rhs(v+h*d)-g.rhs(v-h*d))/(2*h)
    w,wp,wpp=[g.pat@(-cross(g.k,z)).T for z in [v,d,dd]]
    rho=np.linalg.norm(w,axis=1)
    xi=w/rho[:,None]
    speed=np.sum(wp*xi,axis=1)
    rot=wp-xi*speed[:,None]
    acc=np.sum(wpp*xi,axis=1)+np.sum(rot*rot,axis=1)/rho
    return dict(speed=speed.tolist(),acc=acc.tolist(),chi=(-acc/rho**3).tolist())
def split(g,v,j):
    # Full instantaneous PDE jet for the trigonometric input, at a point of odd symmetry.
    w=-cross(g.k,v);sign=g.pat[j]
    om=w@sign
    rho=float(np.linalg.norm(om));xi=om/rho
    lag=-g.x*sign
    lap=w@lag
    A=-(v*sign)@g.k.T
    lapA=-(v*lag)@g.k.T
    bilap=w@(g.x**2*sign)
    strain_hess= -w@((g.k*(A@g.k)).sum(axis=0)*sign)
    vis=g.nu
    y=A@xi+vis*lap/rho
    rot=y-xi*(xi@y)
    turn=float(rot@rot)
    p=pressure(g,v,j,xi)
    visc1=2*vis*float(xi@(lapA@xi))
    visc2=2*vis*float(xi@(A@lap))/rho
    comm=-2*vis*float(xi@strain_hess)/rho
    bi=vis**2*float(xi@bilap)/rho
    value=turn-p+visc1+visc2+comm+bi
    return dict(rho=rho,turn=turn,pressure_hessian=p,lapA=visc1,A_lap=visc2,commutator=comm,bilap=bi,
                pde_acc_over_rho=value,pde_chi=-value/rho**2)
def run(key):
    b=json.loads(Path(key+'.json').read_text())
    g=Grid(b['n']);s=np.load(key+'.npz');v,d=s['v'],s['dv']
    out=[]
    for i,r in enumerate(b['rows']):
        t=r['t']
        if t<(.4 if g.n==256 else .24)-1e-10 or t>.96+1e-10:continue
        row=dict(t=t,**second(g,v[i],d[i]))
        if round(t,6) in ((.5,.6,.68,.8) if g.n==256 else (.4,.5,.55,.6,.65,.68,.7,.75,.8)):
            row['split4']=split(g,v[i],4)
            print(key,t,round(row['chi'][4],5),round(row['split4']['pde_chi'],5),flush=True)
        out.append(row)
    Path('curve-'+key+'.json').write_text(json.dumps(out,allow_nan=False)+'\n')
if __name__=='__main__':run(sys.argv[1])
