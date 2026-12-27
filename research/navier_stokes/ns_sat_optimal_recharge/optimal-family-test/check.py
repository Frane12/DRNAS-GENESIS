import numpy as np
from scipy.integrate import solve_ivp, simpson
from scipy.linalg import eig
import json
from pathlib import Path
N=16
nu0=1.
results=[]
for M,tol in [(16,1e-10),(32,1e-11),(64,1e-12)]:
    n=np.arange(-M,M+1); X=1+N*N*n*n
    J=(np.eye(len(n),k=-1)-np.eye(len(n),k=1))/2
    ell,phi=eig(np.diag(n*n)+J/N)
    k=np.argmin(abs(ell)); phi=phi[:,k].real; phi/=phi[M]
    mu=1+N*N*ell[k].real
    def A(t): return 2*N*np.exp(-N*N*t)
    def mat(t): return -np.diag(X)-A(t)*J
    def rhs(t,y): return mat(t)@y
    # slow time tau, all three velocity components represented exactly by invariant subspace
    T=np.log(N*N)/(N*N)
    ts=np.linspace(0,T,2001)
    sol=solve_ivp(rhs,[0,T],phi,method='BDF',jac=lambda t,y:mat(t),rtol=tol,atol=tol*1e-3,t_eval=ts)
    assert sol.success
    y=sol.y
    p=np.pad(y,((1,1),(0,0)))
    b=-A(ts)*(np.pad(p,((1,1),(0,0)))[:-2]-np.pad(p,((1,1),(0,0)))[2:])/2
    bp=b[1:-1]
    Et=.25*np.sum(y*y,axis=0); Zt=.5*np.sum(X[:,None]*y*y,axis=0); Dt0=.5*np.sum(X[:,None]**2*y*y,axis=0); Pt0=.5*np.sum(X[:,None]*y*bp,axis=0)
    for eps in [1e-4,1e-5,1e-6]:
        E=Et+eps**2*A(ts)**2/4
        Z=Zt+eps**2*N**2*A(ts)**2/2
        P=eps*Pt0; D=eps*(Dt0+eps**2*N**4*A(ts)**2/2); H=P-D
        m=Z/(2*E); B=eps**2*.5*np.sum(b*b,axis=0)
        d=np.pad((X[:,None]-m)*y,((1,1),(0,0)))-b/2
        L=eps*(.5*np.sum(d*d,axis=0)+eps**2*(N*N-m)**2*A(ts)**2/2)
        delta=4*eps*L/B
        Hcheck=B/(4*eps)-eps*Z*Z/(2*E)-L
        j=simpson(np.maximum(H,0)**2/Z**3/eps,x=ts)
        cross=np.where(H<=0)[0]
        results.append(dict(M=M,tol=tol,epsilon=eps,mu=mu,r_initial=float(Dt0[0]/(2*Et[0])/(Zt[0]/(2*Et[0]))**2-1),delta0=delta[0],H0=H[0],first_nonpositive_tau=ts[cross[0]] if len(cross) else None,J_global_numeric=j,J_over_eps=j/eps,late_tau=T,H_late=H[-1],identity_error=float(np.max(abs(H-Hcheck))),outer_scalar_max=float(np.max(abs(y[[0,-1]])))))
print(json.dumps(results,indent=2))
Path(__file__).with_name('results.json').write_text(json.dumps(results,indent=2)+'\n')
