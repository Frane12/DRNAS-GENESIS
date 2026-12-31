"""One-sided approach t=T-h to the rank-one endpoint of the same p3 pair.
nu=1, T=1, A(0)=0.3. Triple Galerkin convergence check. No PDE proof by sampling."""
from terminals import basis, np, json, Path

def run(K,M):
    U, u0, c, third, kk, coeff, grid, Q, sq, q, propagate=basis(K,M)
    aT=.3*np.exp(-1.)
    F0=1519/150*aT**2
    D=aT**2*Q(coeff(q(U)))
    W=-(kk+2)*D
    Wperp=W-D*(D@W)/(D@D)
    kappa=F0/2*(Wperp@Wperp)
    assert kappa>0 and abs(Q(c)@W)<1e-13
    rows=[]
    for h in [1.e-3,1.e-4,1.e-5,1.e-6]:
        A=aT*np.exp(h)
        a,g,l=np.split(grid(np.exp(-h)*propagate(np.vstack([u0,c,third]), A,h,False)),3)
        a=a*A;g=-A**2*g;l=-A**3*l
        fa=q(a)
        sa=np.sqrt(sq(a))
        ag=(a*g).sum(axis=0)
        cpp=np.mean(sa*sq(g)+np.divide(ag*ag,sa,out=np.zeros_like(sa),where=sa>0)-(fa*l).sum(axis=0))
        F=(A**4*np.mean(sq(U)**2)-np.mean(sq(a)**2))/4+1519/150*A*A
        d=A*A*Q(coeff(q(U)))
        z=Q(np.exp(-h)*propagate(coeff(fa), A,h,True))
        dd=d@d;zz=z@z;dz=d@z
        zperp=z-d*(dz/dd)
        lmax=(dd+zz+np.hypot(dd-zz,2*dz))/2
        lmin=F*dd*(zperp@zperp)/lmax
        Cprime=-np.mean((fa*g).sum(axis=0))
        assert abs(Cprime-A*A*(Q(c)@z))<2e-13
        assert abs(cpp)<.01*h
        rows.append(dict(h=h,lambda_over_h2=lmin/h**2,ratio=lmin/h**2/kappa,
                         first=Cprime,second=cpp,
                         W_relative_L2=np.linalg.norm((z-d)/h-W)/np.linalg.norm(W),
                         projected_fraction=(Q(c)@zperp)**2/(zperp@zperp)/.5))
    assert abs(rows[-1]['ratio']-1)<.01 and rows[-1]['W_relative_L2']<.01
    return dict(K=K,M=M,kappa=kappa,rows=rows)
if __name__=='__main__':
    data=[run(K,6*K) for K in (8,24,48)]
    Path('rank.json').write_text(json.dumps(data,indent=2))
    print(data[-1])
