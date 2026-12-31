"""Independent enumeration of complete cycles, all signs, non-contiguous receiver times."""
import json
from itertools import product
from replay import np,Box,proj,adv,nu,rhs,here,dot,cross
b=Box(2,2,nu)
K=np.array(list(product(range(-2,3),repeat=3)))
K=K[(K*K).sum(1)>1]  # constant high mask
idx={tuple(k):i for i,k in enumerate(K)}
J=np.array([(i,j,l) for i,x in enumerate(K) for j,y in enumerate(K)
            if j>i and (l:=idx.get(tuple(-x-y),-1))>j])
# Repeated vectors imply collinearity and give exactly zero per transverse cycle.
sigma=np.sum(K[J]**2,axis=(1,2))
sigma_vals=np.unique(sigma)
def unpack(v):
    x,y,z=K.T
    sign=np.where(x<0,-1,1)
    a=v[:,2+z*sign,2+y*sign,abs(x)].T
    return np.where((x<0)[:,None],a.conj(),a)
def pair(a,c):return np.sum(a*c,axis=1)
def evaluate(a,*sources):
    """Sum six ordered advections using the squared frequency difference."""
    out=np.zeros((1+len(sources),len(J)),complex)
    for i in range(3):
        p,q,r=np.roll(J,i,axis=1).T
        fac=-1j*(pair(K[r],K[r])-pair(K[q],K[q]))
        t=fac*pair(a[p],K[q])
        g=pair(a[q],a[r])
        out[0]+=t*g
        for n,s in enumerate(sources):
            out[n+1]+=fac*pair(s[p],K[q])*g+t*(pair(s[q],a[r])+pair(a[q],s[r]))
    return out
def rot(a):
    p,q,r=J.T
    out=np.zeros(len(J),complex)
    for i in range(3):
        for x,y in [(p,q),(q,p)]:
            out+=pair(K[r],K[r])*pair(a[r],np.cross(a[x],np.cross(1j*K[y],a[y])))
        p,q,r=r,p,q
    return out
def ip(x,y):return np.sum(b.mult*dot(x.conj(),y).real)
def seed():
    rng=np.random.default_rng(411)
    u=proj(b,b.ft(rng.standard_normal((3,)+b.shape)))
    u[:,2,2,0]=0
    return u/np.sqrt(ip(u,u))
mask=[(.2,.5),(.8,1.2),(1.4,1.6)]
def run(dt):
    u=seed()
    X=np.stack([u,0*u])
    count=round(mask[-1][-1]/dt)
    sums=np.zeros((5,len(J)),complex)
    worst=np.zeros(6)
    costs=np.zeros(4)
    for i in range(count+1):
        t=i*dt
        d=rhs(b,X)
        u,w=X
        B=proj(b,w)
        l=w-B
        z=u-w
        raw=-proj(b,adv(b,b.inv(w),B))
        # Independent implementation of the projected transposed gradient.
        l_grid=b.inv(l)
        g=np.array([dot(b.inv(1j*k*u),l_grid) for k in b.w])
        remainder=proj(b,b.ft(g)-adv(b,b.inv(z),B))
        total=proj(b,d[1])+nu*b.L*B
        sweep=1j*dot(b.w,[.7,-.31,.5])*B
        a=unpack(B)
        tri,src,err,full,shift=evaluate(a,*map(unpack,(raw,remainder,total,sweep)))
        high=B*(b.L>1)
        p=ip(b.L*high,b.N(high))
        heat=nu*sigma
        W=np.zeros_like(heat)
        D=0
        for lo,hi in mask:
            f,h=round(lo/dt),round(hi/dt)
            D+=float(f<i<h)+.5*float(i in (f,h))
            if i<h:
                W+=np.exp(-heat*max(0,f-i)*dt)*(-np.expm1(-heat*(h-max(f,i))*dt))/heat
        wt=dt*(.5 if i in (0,count) else 1.)
        sums[0]+=dt*D*tri
        sums[1]+=wt*W*src
        sums[2]+=wt*W*err
        sums[3]+=wt*W*full
        sums[4]+=wt*W*abs(src)
        grad=np.stack([1j*k*B for k in b.w])
        G=np.array([[ip(x,y) for x in grad] for y in grad])
        g0=np.array([ip(x,raw) for x in grad])
        best=raw-np.einsum("i,ijkl...->jkl...",np.linalg.pinv(G)@g0,grad)
        costs+=np.array([wt*ip(raw,raw),wt*ip(best,best),wt*ip(remainder,remainder),
                         dt*D*nu*ip(b.L*high,b.L*high)])
        worst=np.maximum(worst,[np.sqrt(ip(total-raw-remainder,total-raw-remainder)),
              abs(tri.sum()-p),max(abs(rot(a)-tri)),max(abs(full-src-err)),max(abs(shift)),
              np.sqrt(np.sum(b.mult*abs(dot(b.w,B))**2))])
        if i<count:
            q=rhs(b,X+dt*d/2)
            v=rhs(b,X+dt*q/2)
            h=rhs(b,X+dt*v)
            X+=dt/6*(d+2*q+2*v+h)
    groups=np.array([sums[:,sigma==s].real.sum(axis=1) for s in sigma_vals])
    np.savetxt(here/f'cycles_{dt}.csv',np.c_[sigma_vals,groups],delimiter=',',
               header='sigma,direct,renewal,remainder,full,absolute_renewal',comments='')
    positive=np.maximum(groups[:,1],0).sum()
    assert worst.max()<1e-10
    assert 0<=positive<=sums[4].real.sum()+1e-10
    assert costs[1]<=costs[0]+1e-10
    return dict(dt=dt,triangles=len(J),rates=len(sigma_vals),worst=dict(zip(
        ['source','physical_work','rotational','cyclic_source','sweeping','div_B'],worst)),
        costs=dict(zip(['source','without_sweep','remainder','dissipation'],costs)),
        direct=sums[0].sum().real, renewal=sums[1].sum().real,remainder=sums[2].sum().real,
        source_absolute=sums[4].sum().real,positive=positive,chi=positive/sums[4].sum().real,
        absolute_complex_error=sum(abs(sums[0]-sums[3])),
        grouped_error=sum(abs(groups[:,0]-groups[:,3])))
if __name__=='__main__':
    data=[run(h) for h in (.025,.0125,.00625)]
    for x,y in zip(data,data[1:]):
        assert y['absolute_complex_error']<.35*x['absolute_complex_error']
    (here/'cycles.json').write_text(json.dumps(data,indent=2)+'\n')
    print(data[-1])
