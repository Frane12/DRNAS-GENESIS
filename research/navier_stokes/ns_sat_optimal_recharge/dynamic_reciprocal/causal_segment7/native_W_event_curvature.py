"""Material signed gradient-source jets to order three, with full generated Fourier support.
Coefficients Taylor normalized. Direct independent Gamma derivative consistency.
No continuum interval certification: double precision polynomial at archived field.
"""
import argparse,json,math,hashlib
from pathlib import Path
import numpy as np
from scipy import fft
import nemesis_blind_global_signed_new as F
B=F.B

def conv(a,b,op,n):
    return sum(op(a[j],b[n-j]) for j in range(n+1))

def series_inv(x):
    y=[1/x[0]]
    for n in range(1,len(x)):y.append(-sum(x[j]*y[n-j] for j in range(1,n+1))/x[0])
    return np.array(y)
def series_sqrt(x):
    assert x[0]>0
    y=[np.sqrt(x[0])]
    for n in range(1,len(x)):y.append((x[n]-sum(y[j]*y[n-j] for j in range(1,n)))/(2*y[0]))
    return np.array(y)

def phase_poly(g,X,n):
    # Evaluate exact exponential coefficient recursion with finite material Taylor X.
    pp=[g.phase(X[0])]
    a=[None]+[1j*sum(g.k[j]*X[k][j] for j in range(3)) for k in range(1,n+1)]
    for k in range(1,n+1): pp.append(sum(j*a[j]*pp[k-j] for j in range(1,k+1))/k)
    return pp
def eval_coefficient(g,spec,pp,n,mult=1):
    if spec[0].ndim==4:return sum(np.einsum("cxyz,xyz->c",spec[j],pp[n-j]*mult,optimize=False) for j in range(n+1)).real
    return sum(np.einsum("xyz,xyz->",spec[j],pp[n-j]*mult,optimize=False) for j in range(n+1)).real

def spectral_jets(g0,u0,nu):
    # Determine actual exact nonzero spectral support, not a floating magnitude cutoff.
    support=np.any(u0!=0,axis=0);K=int(math.ceil(math.sqrt(float(g0.k2[support].max()))))
    assert K<=g0.cut
    M=fft.next_fast_len(8*K+2,real=True)
    while M%2:M=fft.next_fast_len(M+1,real=True)
    assert M>8*K
    g=B.Grid(M,2);u=B.embed(u0,g0,g) if M>=g0.n else None
    if u is None:
        # g0 has many zero-padding modes; embed only exact nonzero coefficients.
        u=np.zeros((3,M,M,M),complex);q=np.where(support);dest=tuple(g0.f[x]%M for x in q);u[(slice(None),)+dest]=u0[(slice(None),)+q]
    us=[u];pr=[];real=[];om=[]
    for n in range(3):
        # Each u^[n] has support (n+1)K; products at this order at most (n+2)K.
        real.append(g.inv(us[n]));om.append(g.inv(g.curl(us[n])))
        rr=np.zeros_like(real[0]);kin=np.zeros_like(real[0][0])
        for j in range(n+1):
            rr+=B.cross(real[j],om[n-j]);kin+=.5*np.sum(real[j]*real[n-j],axis=0)
        N=g.fwd(rr);del rr
        pp=-1j*g.dotk(N)*g.ki-g.fwd(kin);del kin
        pp[0,0,0]=0
        mask=g.k2<=((n+2)*K)**2
        # Exact polynomial support zero outside: log roundoff leakage before masking.
        leakage=max(float(np.max(abs(N[:,~mask]))),float(np.max(abs(pp[~mask])))) if np.any(~mask) else 0.
        pr.append(pp*mask)
        un=(g.project(N)-nu*g.k2*us[n])/(n+1);un*=mask
        us.append(un);del N,pp,un,mask
        print("JET_ORDER",json.dumps(dict(n=n,padding=M,K=K,max_leakage=leakage)),flush=True)
    del real,om
    return g,us,pr,K


def w_endpoint(g,us,pr,pos):
    X=[np.array(pos,float)]
    for n in range(3):
        pp=phase_poly(g,X,n);X.append(eval_coefficient(g,us,pp,n)/(n+1))
    pp=phase_poly(g,X,3)
    def ug(n,ds,lap=False):
        mult=1
        for i in ds:mult=mult*1j*g.k[i]
        if lap:mult=mult*(-g.k2)
        return eval_coefficient(g,us,pp,n,mult)
    G=np.array([np.column_stack([ug(n,(j,)) for j in range(3)]) for n in range(3)])
    dG=np.array([[np.column_stack([ug(n,(i,j)) for j in range(3)]) for i in range(3)] for n in range(4)])
    ddG=np.array([[[np.column_stack([ug(n,(i,j,k)) for k in range(3)]) for j in range(3)] for i in range(3)] for n in range(3)])
    dLG=np.array([[np.column_stack([ug(n,(i,j),True) for j in range(3)]) for i in range(3)] for n in range(3)])
    dK=np.array([[[[eval_coefficient(g,pr,pp,n,-1j*g.k[i]*g.k[j]*g.k[k]) for k in range(3)] for j in range(3)] for i in range(3)] for n in range(3)])
    DF=np.array([[-sum(dG[l,i]@G[n-l]+G[l]@dG[n-l,i] for l in range(n+1)) for i in range(3)] for n in range(3)])
    J=np.array([[sum(np.einsum("l,lxy->xy",G[l,:,i],dG[n-l]) for l in range(n+1)) for i in range(3)] for n in range(3)])
    return dict(G=G,dG=dG,ddG=ddG,dLG=dLG,dK=dK,DF=DF,J=J)
def signed_w_jets(g0,u0,x,nu):
    g,us,pr,K=spectral_jets(g0,u0,nu);a,b=[w_endpoint(g,us,pr,p) for p in x]
    delta=lambda k:a[k]-b[k]
    T=delta("dG");U=delta("ddG");L=delta("dLG");F=delta("DF");P=-delta("dK");J=-delta("J")
    dot=lambda a,b:float(np.sum(a*b))
    WD=np.array([nu*conv(T,F,dot,n) for n in range(3)])
    WP=np.array([nu*conv(T,P,dot,n) for n in range(3)])
    WC=np.array([nu*conv(T,J,dot,n) for n in range(3)])
    WL=np.array([-nu**2*conv(U,U,dot,n) for n in range(3)])
    WF=np.array([nu**2*(conv(U,U,dot,n)+conv(T,L,dot,n)) for n in range(3)])
    W=np.array([nu/2*conv(T,T,dot,n) for n in range(4)])
    dW=np.array([(n+1)*W[n+1] for n in range(3)])
    residual=WD+WP+WC+WL+WF-dW
    assert np.max(abs(residual))<1e-7*max(1.,np.max(abs(dW))),residual
    return dict(K=K,padding=g.n,W=W[0],derivatives={k:(np.array([1.,1.,2.])*v).tolist() for k,v in [("Wprime",dW),("deformation",WD),("pressure",WP),("commutator",WC),("dissipation",WL),("diffusion",WF)]},balance=residual.tolist())
def audit_file(path):
    z=np.load(path);u=z["u"];x=z["x"];nu=float(z["nu"]);g0=B.Grid(int(z["n"]),2)
    a=signed_w_jets(g0,u,x,nu);a.update(t=float(z["t"]),field=hashlib.sha256(u.tobytes()).hexdigest(),pair=hashlib.sha256(x.tobytes()).hexdigest());return a
if __name__=="__main__":
    import sys
    out=[]
    for p in sys.argv[1:]:
        q=audit_file(p);out.append(q);print("DENSE_W_EVENT_JET",json.dumps(q),flush=True)
    Path("dense_w_event_jets.json").write_text(json.dumps(out,indent=2))
