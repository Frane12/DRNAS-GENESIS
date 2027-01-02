"""Cross-check the companion PDF on the same K5 states, including all seventh-order work."""
from measure import *
from geometry import fft

def endpoint(path):
    t,N,a,x=field(path)
    K=a.shape[-1]-1
    n=fft.next_fast_len(7*K+1,real=True)
    g=Grid(a,n)
    u=np.stack([g.real(b) for b in a])
    q=np.zeros(g.sh)
    mag=np.einsum('i...,i...->...',u,u)
    # Fourier pressure from velocity products including all modes through 2K.
    ph=np.zeros(g.box,complex)
    for i,j in IJ:
        ph-=(1 if i==j else 2)*g.freq[i]*g.freq[j]*fft.rfftn(u[i]*u[j],norm='forward')
    ph/=g.qfull
    p6=visc=gal=0.
    proj=np.zeros_like(a)
    for i in range(3):
        dp=fft.irfftn(-1j*g.freq[i]*ph,s=g.sh,norm='forward',overwrite_x=True)
        p6+=np.mean(mag**2*u[i]*dp)
        adv=np.zeros_like(q)
        for j in range(3):
            adv+=u[j]*g.real(1j*g.k[j]*a[i])
        proj[i]=g.hat(dp-adv)-NU*g.q*a[i]
        gal+=np.mean(mag**2*u[i]*g.real(proj[i]))
        del dp,adv
    for j in range(3):
        dot=np.zeros_like(q)
        for i in range(3):
            du=g.real(1j*g.k[j]*a[i])
            visc+=NU*np.mean(mag**2*du**2)
            dot+=u[i]*du
        visc+=4*NU*np.mean(mag*dot**2)
    return dict(t=t,N=N,pad=n,P6=p6,viscous=-visc,Y=np.mean(mag**3),full=p6-visc,
                projected=gal,field_sha=sha(path.read_bytes()))

def jerk(path):
    t,N,a,x=field(path)
    g=Grid(a)
    u=np.stack([g.real(b) for b in a])
    w=np.stack([g.real(b) for b in g.spin])
    def crosshat(a,b):
        return np.stack([g.hat(a[i]*b[j]-a[j]*b[i]) for i,j in [(1,2),(2,0),(0,1)]])
    def proj(b):
        k=g.k
        d=sum(k[i]*b[i] for i in range(3))/np.maximum(g.q,1)
        return b-np.stack([v*d for v in k])
    R=proj(crosshat(u,w))-NU*g.q*a
    rt=np.stack([g.real(z) for z in R])
    wt=np.stack([g.real(1j*(g.k[i]*R[j]-g.k[j]*R[i])) for i,j in [(1,2),(2,0),(0,1)]])
    Rt=proj(crosshat(rt,w)+crosshat(u,wt))-NU*g.q*R
    del wt,w
    # True material derivative of the Galerkin acceleration.
    acc=rt.copy()
    for i in range(3):
        for j in range(3):
            acc[i]+=u[j]*g.real(1j*g.k[j]*a[i])
    jrk=np.stack([g.real(b) for b in Rt])
    for i in range(3):
        for j in range(3):
            jrk[i]+=2*u[j]*g.real(1j*g.k[j]*R[i])+acc[j]*g.real(1j*g.k[j]*a[i])
        for j,l in IJ:
            jrk[i]-=(1 if j==l else 2)*u[j]*u[l]*g.real(g.k[j]*g.k[l]*a[i])
    def gram(x):
        m=x.reshape(3,-1)
        return (m@m.T)/g.size
    result=dict(t=t,N=N,acceleration=gram(acc),jerk=gram(jrk),field_sha=sha(path.read_bytes()))
    del rt,u,jrk,acc
    # Z, I = int |S|^3 via Eulerian jet on the retained solver, no temporal difference.
    q=np.zeros(g.sh)
    b=np.zeros_like(q)
    c=np.zeros_like(q)
    for i,j in IJ:
        v,r,h=[g.real(.5j*(g.k[i]*y[j]+g.k[j]*y[i])) for y in (a,R,Rt)]
        f=1 if i==j else 2
        q+=f*v*v;b+=f*v*r;c+=f*(r*r+v*h)
    h=np.sqrt(q)
    z=q.mean()
    I=np.mean(q*h)
    dI=3*np.mean(b*h)
    ddI=3*np.mean(h*c+np.divide(b*b,h,out=np.zeros_like(b),where=h>0))
    V=2*dI/(3*I)-2*b.mean()/z
    Vt=2*(ddI/I-(dI/I)**2)/3-2*c.mean()/z+(2*b.mean()/z)**2
    return dict(**result,logC=V,Cdd=I**(2/3)/z*(Vt+V*V),Zdd=2*c.mean())

def checks(root):
    for lane in ['N96x1','N64x1']:
        for f,r in frames(root,lane):
            if r[2]=='0' and float(r[1])>0:continue
            for name,fn in [('sixth',endpoint),('jerk',jerk)]:
                dest=root/name/lane
                dest.mkdir(parents=True,exist_ok=True)
                output=dest/(f.stem+'.json')
                if not output.exists():
                    d=fn(f)
                    save(output,d)
                    print(name,lane,r[2],d.get('P6'),d.get('Cdd'),flush=True)

if __name__=='__main__':
    root=Path(sys.argv[1]).resolve()
    checks(root)
    measure(root,'N96x1',lambda r:r[2]=='2',160)
