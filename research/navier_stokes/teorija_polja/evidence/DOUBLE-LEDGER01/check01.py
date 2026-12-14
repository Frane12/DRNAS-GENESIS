"""Joint physical-layer and spectral enstrophy ledger, instantaneous T3 checks."""
from fractions import Fraction as F
from random import Random
import json, math
import numpy as np

def exact():
    rng=Random(261214); counts={'spectral':0,'physical':0,'price':0,'negative':0}
    for _ in range(3000):
        x=F(rng.randrange(0,20001),13); rho=F(rng.randrange(0,20001),19)
        k=F(2)**rng.randrange(-7,6); h=F(2)**rng.randrange(-7,6)
        n=rng.randrange(1,12); ks=[k*2**j for j in range(n)]; hs=[h*2**j for j in range(n)]
        clip=lambda z:min(F(1),max(F(0),z)); pos=lambda z:max(F(0),z)
        W=lambda x,k:clip((x/k**2-1)/3)
        T=sum((a*a*W(x,a) for a in ks),F(0))
        assert 3*T==pos(x-k*k)-pos(x-4*ks[-1]**2)
        assert min(x,k*k)+3*T+pos(x-4*ks[-1]**2)==x
        counts['spectral']+=2
        phi=lambda a:(pos(rho-a)**2-pos(rho-2*a)**2)/2
        mass=sum((phi(a) for a in hs),F(0))
        lo=(rho*rho-pos(rho-h)**2)/2; hi=pos(rho-2*hs[-1])**2/2
        assert lo+mass+hi==rho*rho/2
        assert mass>=0 and lo>=0 and hi>=0
        # First and second derivatives of the convex scalar layer pieces.
        first=[min(rho,h)]+[min(pos(rho-a),a) for a in hs]+[pos(rho-2*hs[-1])]
        second=[int(rho<h)]+[int(a<rho<2*a) for a in hs]+[int(rho>2*hs[-1])]
        assert sum(first)==rho
        counts['physical']+=3
        if rho not in set(hs+[2*hs[-1]]):
            assert sum(second)==1
            counts['physical']+=1
        c=F(rng.randrange(1,40),rng.randrange(1,30)); A=F(rng.randrange(1,101),rng.randrange(1,30)); B=A+F(rng.randrange(0,40),17); C=A*F(rng.randrange(0,101),100)
        P=A*C/((B+c)*(A+c/2)); z=C-3*c*P/2
        assert 0<=P<=1
        assert C>=P*(A+3*c/2+c*c/(2*A))
        assert z>=0 and z*z>=2*(c*P)**2
        counts['price']+=3
    for n in (1,2,4,8,16,32,64):
        assert sum((F(1,2**j) for j in range(n)),F(0))==2*(1-F(1,2**n))
        counts['negative']+=1
    return {'checks':sum(counts.values()),'breakdown':counts,'failures':0}

def ledger(u,nu=.01,matrix=False):
    n=u.shape[-1]; axes=(-3,-2,-1); q=np.rint(np.fft.fftfreq(n,1/n)); k=np.array(np.meshgrid(q,q,q,indexing='ij')); x=np.sum(k*k,axis=0); safe=np.where(x>0,x,1)
    hat=lambda f:np.fft.fftn(f,axes=axes,norm='forward')
    inv=lambda v:np.fft.ifftn(v,axes=axes,norm='forward').real
    v=hat(u); om=1j*np.cross(k,v,axis=0); omega=inv(om)
    assert np.max(np.abs(np.sum(k*v,axis=0)))<1e-10
    mask=np.max(np.abs(k),axis=0)<n/3
    assert np.max(np.abs(v[:,~mask]))<1e-10
    proj=lambda a:(a-k*np.sum(k*a,axis=0)/safe)*mask
    N=proj(hat(np.cross(u,omega,axis=0)))
    adv=-proj(hat(sum(u[i]*inv(1j*k[i]*v) for i in range(3))))
    op=float(np.sqrt(np.sum(np.abs(N-adv)**2))); assert op<1e-10
    energy=np.sum(np.abs(v)**2,axis=0)/2; work=np.sum((v.conj()*N).real,axis=0)
    Z=float(np.sum(x*energy)); P=float(np.sum(x*work)); loss=float(2*nu*np.sum(x*x*energy)); D=float(2*nu*Z)
    ks=[1.,2.,4.]; weights=[np.minimum(x,ks[0]**2)] + [3*K*K*np.clip((x/K**2-1)/3,0,1) for K in ks] + [np.maximum(x-4*ks[-1]**2,0)]
    spectral=[dict(Z=float(np.sum(W*energy)),P=float(np.sum(W*work)),loss=float(2*nu*np.sum(x*W*energy))) for W in weights]
    rho=np.sqrt(np.sum(omega**2,axis=0)); xi=np.divide(omega,rho,out=np.zeros_like(omega),where=rho>0)
    grad=np.array([inv(1j*k[i]*om) for i in range(3)])
    gr=np.sum(grad*xi[None,...],axis=1); gm=np.sum(gr**2,axis=0); gd=np.maximum(0,np.sum(grad**2,axis=(0,1))-gm)
    A=np.array([inv(1j*k[i]*v) for i in range(3)]); S=(A+A.swapaxes(0,1))/2
    stretch=np.einsum('i...,ij...,j...->...',xi,S,xi); prod=float(np.mean(rho*rho*stretch))
    hs=[.5,1.,2.,4.,8.]
    pos=lambda a:np.maximum(a,0.)
    phi=[(rho*rho-pos(rho-hs[0])**2)/2]+[(pos(rho-h)**2-pos(rho-2*h)**2)/2 for h in hs]+[pos(rho-2*hs[-1])**2/2]
    first=[np.minimum(rho,hs[0])]+[np.clip(rho-h,0,h) for h in hs]+[pos(rho-2*hs[-1])]
    # Half-open bands assign a shared endpoint to one component. The
    # continuum derivative formula is a.e.; grid ties are a convention.
    second=[(rho<hs[0]).astype(float)]+[((rho>=h)&(rho<2*h)).astype(float) for h in hs]+[(rho>=2*hs[-1]).astype(float)]
    physical=[]
    for a,b,c in zip(phi,first,second):
        ratio=np.divide(b,rho,out=np.zeros_like(rho),where=rho>0)
        physical.append(dict(Z=float(a.mean()),P=float(np.mean(b*rho*stretch)),loss=float(nu*np.mean(c*gm+ratio*gd))))
    # At exact zeros on a finite sample grad omega may be nonzero; the
    # continuum zero set has zero gradient a.e. Account explicitly for this
    # discrete exceptional sample, without pretending a directional split.
    zero_defect=float(nu*np.mean((rho==0)*np.sum(grad**2,axis=(0,1))))
    totals={'spectral':{key:sum(r[key] for r in spectral) for key in ('Z','P','loss')},'physical':{key:sum(r[key] for r in physical) for key in ('Z','P','loss')}}
    err=max(abs(totals['spectral'][key]-val) for key,val in [('Z',Z),('P',P),('loss',loss)])
    err=max(err,abs(totals['physical']['Z']-Z),abs(totals['physical']['P']-P),abs(totals['physical']['loss']+zero_defect-loss),abs(prod-P))
    assert err<1e-10*max(1.,Z,abs(P),loss),(err,totals)
    result=dict(n=n,nu=nu,Z=Z,P=P,loss=loss,energy_loss_rate=D,totals=totals,identity_defect=err,operator_defect=op,zero_sample_correction=zero_defect,physical=physical,spectral=spectral)
    if matrix:
        chi=[np.divide(2*a,rho*rho,out=np.zeros_like(rho),where=rho>0) for a in phi]
        chi[0]=chi[0]+(rho==0)
        R=[np.sqrt(W/safe) for W in weights]
        z=[inv(H*om) for H in R]
        joint=np.array([[nu*np.mean(c*np.sum(f*f,axis=0)) for f in z] for c in chi])
        expected=np.array([2*nu*r['Z'] for r in spectral]); rows=np.array([2*nu*r['Z'] for r in physical])
        comm=[]
        for c in chi:
            cv=hat(c*omega); total=0.
            for H,f in zip(R,z):
                total+=nu*float(np.mean(np.sum(f*(c*f-inv(H*cv)),axis=0)))
            comm.append(total)
        ed=max(float(np.max(abs(joint.sum(axis=0)-expected))),abs(float(joint.sum())-D),float(np.max(abs(joint.sum(axis=1)-rows-comm))))
        assert ed<1e-10*max(1.,D)
        result.update(matrix=joint.tolist(),matrix_defect=ed,max_row_difference=float(np.max(abs(joint.sum(axis=1)-rows))),commutator=comm)
    return result

def synthetic():
    out=[]
    for n in (24,32):
        q=2*np.pi*np.arange(n)/n;x,y,z=np.meshgrid(q,q,q,indexing='ij')
        for a,b in [(1.,.12),(2.,-.4),(.3,1.)]:
            u=(a*np.array([0.,1.,.3])[:,None,None,None]*np.cos(x)[None,...]
               +b*np.array([.4,1.,-1.])[:,None,None,None]*np.cos(y+z)[None,...]
               +a*np.array([1.,-1.,0.])[:,None,None,None]*np.sin(x+y+z)[None,...])
            out.append(ledger(u,matrix=True))
    return out

if __name__=='__main__':
    r=dict(exact=exact(),synthetic=synthetic(),scope='instantaneous periodic checks; not DNS, not R3 continuation proof')
    print(json.dumps(r,indent=2,allow_nan=False))
