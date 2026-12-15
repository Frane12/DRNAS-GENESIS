"""EXIT-WINDOW02: exact scalar regressions and full periodic RHS diagnostics, not DNS."""
import json, sys, math
from fractions import Fraction as F
from random import Random
import numpy as np


def exact():
    rng=Random(2026121505); count=0
    for _ in range(3000):
        y,M,g,H,nu=[F(rng.randrange(1,100),rng.randrange(1,40)) for i in range(5)]
        y=min(y,M*M); a=F(rng.randrange(0,20),19); a=min(a,F(1))
        theta=F(rng.randrange(1,100),100)
        # Young slack: theta*nu*g² + H²/(4 theta nu) - H*g.
        assert 4*theta*nu*(theta*nu*g*g+H*H/(4*theta*nu)-H*g)==(2*theta*nu*g-H)**2; count+=1
        # Comparison after multiplication by y and subtraction from the envelope.
        r=F(rng.randrange(0,101),100); U=M*M; yy=r*r*U
        assert U>=yy and M**3>=r**3*M**3; count+=1
        # Normalize the optimized residual threshold: minimum is determined by a quadratic.
        c=H*H/(2*nu); b=yy
        polynomial=b*theta*theta+3*c*theta-2*c
        derivative_numerator=theta*(theta*b+c)-2*c*(1-theta)
        assert derivative_numerator==polynomial; count+=1
        # Exact scalar no-exit equality, finite increments in squared y.
        q0=M**4; take=a*q0; q1=q0-take
        assert q1>=0 and q0-q1==take; count+=1
    return count


def rhs_cases():
    out=[]
    for n in (16,24):
        k1=np.fft.fftfreq(n,1/n); k=np.array(np.meshgrid(k1,k1,k1,indexing='ij'))
        x=np.sum(k*k,axis=0); safe=np.maximum(x,1); mask=(np.max(abs(k),axis=0)<n/3)
        axes=(-3,-2,-1)
        hat=lambda v: np.fft.fftn(v,axes=axes,norm='forward')
        inv=lambda v: np.fft.ifftn(v,axes=axes,norm='forward').real
        def proj(v):return (v-k*np.sum(k*v,axis=0)/safe)*mask
        def grad(v):return np.array([inv(1j*k[i]*v) for i in range(3)])
        def inner(a,b):return float(np.mean(np.sum(a*b,axis=0)))
        def nl(v):
            u=inv(v); om=inv(1j*np.cross(k,v,axis=0)); return proj(hat(np.cross(u,om,axis=0)))
        for seed in (17,71,233):
            r=np.random.default_rng(seed)
            # Three reproducible solenoidal low-band initial pairs; no time integration.
            cutoff=(x>0)&(x<=16)
            u=proj(hat(r.normal(size=(3,n,n,n))))*cutoff
            p=proj(hat(r.normal(size=(3,n,n,n))))*cutoff
            u=u/np.sqrt(inner(inv(u),inv(u)));p=.7*p/np.sqrt(inner(inv(p),inv(p)))
            for nu in (.003,.08):
                # Approximation time derivative is heat-only at this instant.
                # f=Pi div(p tensor p)=-N(p).
                e=u-p; E=inv(e); P=inv(p); gp=grad(p); ge=grad(e)
                N=nl(u); f=-nl(p); edot=N-nu*x*e
                strain=float(np.mean(np.einsum('i...,j...,ij...->...',E,E,gp)))
                g2=float(np.mean(np.sum(ge*ge,axis=(0,1))))
                y=inner(E,E); ydot=2*inner(E,inv(edot)); work=inner(E,inv(f))
                defect=abs(ydot/2+nu*g2+strain+work)
                H=float(np.sqrt(np.mean(np.sum(P*P,axis=0)**2)))
                tensor_slack=H*math.sqrt(g2)-abs(work)
                assert defect<1e-10 and tensor_slack>=-1e-10
                for theta in (.2,.5,.8):
                    # No small-data margin is imposed on periodic fields.
                    rhs=-strain+H*H/(4*theta*nu)
                    slack=rhs-(ydot/2+(1-theta)*nu*g2)
                    assert slack>=-1e-10
                    out.append(dict(n=n,seed=seed,nu=nu,theta=theta,y=y,g2=g2,identity_defect=defect,tensor_slack=tensor_slack,young_slack=slack))
    return out


def optimize():
    rows=[]
    for b in (0.,.01,1.,100.):
        for c in (.0001,.01,1.,100.):
            theta=4*c/(3*c+math.sqrt(9*c*c+8*b*c))
            target=lambda t:(b+c/t)**2/(1-t)
            assert 0<theta<1
            err=abs(b*theta*theta+3*c*theta-2*c)/(b+c)
            assert err<1e-14
            assert target(theta)<=min(target(i/1000) for i in range(1,1000))*(1+1e-12)
            rows.append(dict(b=b,c=c,theta=theta,relative_stationarity=err,threshold_ratio_vs_half=target(theta)/target(.5)))
    return rows


if __name__=='__main__':
    count=exact(); rows=rhs_cases(); opt=optimize()
    result=dict(exact_checks=count,rhs_diagnostics=len(rows),unique_field_viscosity_pairs=len(rows)//3,optimization_cases=len(opt),max_identity_defect=max(r['identity_defect'] for r in rows),min_tensor_slack=min(r['tensor_slack'] for r in rows),min_young_slack=min(r['young_slack'] for r in rows),max_stationarity_defect=max(r['relative_stationarity'] for r in opt),rows=rows,optimization=opt,scope='periodic instantaneous full nonlinear RHS and scalar regression only; conditional R3 theorem; no evolved DNS',global_R3='OPEN')
    with open(sys.argv[1] if len(sys.argv)>1 else 'result.json','w') as f:json.dump(result,f,indent=2,allow_nan=False)
    print(json.dumps({k:v for k,v in result.items() if k not in ('rows','optimization')}))
