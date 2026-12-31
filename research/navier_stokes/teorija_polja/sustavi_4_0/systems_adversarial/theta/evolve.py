"""One unforced pressure-projected trajectory per run. Mean on the 2pi torus."""
import sys
from pathlib import Path
import numpy as np
from scipy import fft
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'h_regeneration'))
from spectral import Box, cross, dot, axes

cases={'A':(8,28,3,.025), 'B':(12,40,5,.025), 'half':(12,40,5,.0125),
       'C':(16,54,7,.0125)}
cuts=[0.,1.,1.5,2.,2.8]
nu=.0008
end=3.6

def initial(b):
    z,y,x=[2*np.pi*v/n for v,n in zip(np.ogrid[tuple(slice(n) for n in b.shape)],b.shape)]
    u=np.empty((3,)+b.shape)
    u[0]=np.sin(2*y)+.002*np.cos(z+.4)+.02*np.sin(y)
    u[1]=.002*np.sin(z)
    u[2]=1.25*np.cos(2*x)+.002*np.cos(y)
    return b.ft(u)

def padded(b,u,f):
    # All quadratic outputs on a grid strictly larger than four times support.
    dims=(b.depth,b.m,b.k)
    shape=tuple(fft.next_fast_len(4*i+1,real=True) for i in dims)
    ix=np.ix_(*(np.arange(-d,d+1)%n for d,n in zip(dims[:2],shape)),np.arange(b.k+1))
    w=np.ogrid[tuple(slice(n) for n in (*shape[:2],shape[2]//2+1))]
    z,y,x=[np.where(a<=n//2,a,a-n) for a,n in zip(w,shape)]
    k=[x,y,z]
    L=dot(k,k)
    def inv(q):
        a=np.zeros((3,)+L.shape,complex)
        a[(slice(None),)+ix]=q
        return fft.irfftn(a,s=shape,axes=axes,norm='forward')
    def F(q):return fft.rfftn(q,axes=axes,norm='forward')
    def I(q):return fft.irfftn(q,s=shape,axes=axes,norm='forward')
    def ip(a,c):return dot(a,c).mean()
    om=1j*cross(b.w,u)
    U,O,lap=map(inv,(u,om,-b.L*om))
    W,T,A=np.zeros((3,)+U.shape)
    for i,ki in enumerate(b.w):
        grad=inv(1j*ki*u)
        W+=O[i]*grad
        A+=U[i]*grad
        T+=U[i]*inv(1j*ki*om)
    adv=F(A)
    # grad p = -longitudinal part of advective term, including all outputs
    gp=-np.array([a*dot(k,adv)/np.maximum(L,1) for a in k])
    hp=sum(ip(O,I(1j*ki*gp)*Oi) for ki,Oi in zip(k,O))
    residual=inv(f+nu*b.L*u)+A+I(gp)
    r2=ip(residual,residual)
    sq=dot(O,O)
    return [ip(W,W),-hp,2*nu*ip(lap,T),-2*nu**2*ip(lap,lap),
            np.sqrt(r2),np.sqrt(ip(I(gp),I(gp))),np.mean(sq**2)/sq.mean()**2]

def work(b,u,f,K):
    mask=b.L>K*K
    v=u*mask
    d=f*mask  # unmodified full tangent at high outputs
    def ip(a,c):return np.sum(b.mult*dot(a.conj(),c).real)
    Lv=b.L*v
    Fv=b.N(v)
    # Three replacements in <Lv, v x curl v>, using complete solenoidal tests
    V,D=b.inv(v),b.inv(d)
    O,C=[b.inv(1j*cross(b.w,a)) for a in (v,d)]
    a=ip(b.L*d,Fv)
    c=ip(Lv,b.ft(cross(D,O)))
    e=ip(Lv,b.ft(cross(V,C)))
    dp=2*nu*ip(Lv,b.L*d)
    p=ip(Lv,Fv)
    diss=nu*ip(Lv,Lv)
    mix=ip(Lv,d+nu*Lv-Fv)
    return [p,diss,a,c,e,dp,mix,ip(v,d+nu*Lv)]

def run(name,folder):
    k,m,z,h=cases[name]
    b=Box(k,m,nu,depth=z)
    u=initial(b)
    rows=[]
    for i in range(round(end/h)+1):
        f=b.rhs(u)
        if i%2==0:
            np.save(folder/f'{name}_{i//2}.npy',np.stack([u,f]))
            row=[i*h,*b.measure(u,f)[:9],*padded(b,u,f)]
            for K in cuts:row.extend(work(b,u,f,K))
            rows.append(row)
        if i*h<end-1e-10:u=b.step(u,f,h)
    head='t E Z Y Yp D Dp div divf tail W2 pressure transport heat residual gradp flatness'.split()
    head.extend(f'{q}{j}' for j in range(len(cuts)) for q in 'p diss a c e dp mix flux'.split())
    np.savetxt(name+'.csv',rows,delimiter=',',header=','.join(head),comments='')
    print(name,len(rows),flush=True)

if __name__=='__main__':run(sys.argv[1],Path(sys.argv[2]))
