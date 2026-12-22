"""Same-field signed local/global alignment diagnostic; no solver implementation."""
import numpy as np
from scipy.fft import rfftn, irfftn
SLOTS=((0,0),(1,1),(2,2),(0,1),(0,2),(1,2))
def dot(p,q): return sum(a*b for a,b in zip(p,q))
def mv(S,p):
    return [S[0]*p[0]+S[3]*p[1]+S[4]*p[2], S[3]*p[0]+S[1]*p[1]+S[5]*p[2], S[4]*p[0]+S[5]*p[1]+S[2]*p[2]]
def diag(ah,nu,M,nread,row):
    n=ah.shape[-1]; b=(n-1)//3; m=nread
    assert ah.shape==(3,n,n,n) and m>=n and m>4*b and m%2==0
    k0=np.rint(np.fft.fftfreq(n)*n).astype(int); i0=np.flatnonzero(abs(k0)<=b); j0=np.arange(b+1)
    v=np.zeros((3,m,m,m//2+1),complex)
    v[:,(k0[i0]%m)[:,None,None],(k0[i0]%m)[None,:,None],j0[None,None,:]]=ah[:,i0[:,None,None],i0[None,:,None],j0[None,None,:]]
    k1=np.rint(np.fft.fftfreq(m)*m)
    k=(k1[:,None,None],k1[None,:,None],np.arange(m//2+1)[None,None,:])
    k2=dot(k,k);safe=np.where(k2>0,k2,1.);cut=(abs(k[0])<=b)&(abs(k[1])<=b)&(abs(k[2])<=b)
    def inv(a): return irfftn(a,s=(m,m,m),axes=(-3,-2,-1),norm='forward',workers=2)
    def fft(a): return rfftn(a,axes=(-3,-2,-1),norm='forward',workers=2)
    def om(a): return [1j*(k[i-2]*a[i-1]-k[i-1]*a[i-2]) for i in range(3)]
    def strain(a):return [.5j*(k[j]*a[i]+k[i]*a[j]) for i,j in SLOTS]
    weights=np.ones(m//2+1);weights[1:-1]=2
    def ip(a,b):return float(sum(np.sum(np.real(x*np.conj(y))*weights) for x,y in zip(a,b)))
    wc=om(v);Sc=strain(v);w=list(map(inv,wc));S=list(map(inv,Sc));u=list(map(inv,v))
    w2=dot(w,w);r=np.sqrt(w2);inv_r=np.divide(1.,r,out=np.zeros_like(r),where=r>0)
    x=[w_i*inv_r for w_i in w];sx=mv(S,x);a=dot(x,sx);ap=np.maximum(a,0)
    Z=float(w2.mean()/2);E=ip(v,v)/2;D=float(sum(np.sum(k2*abs(p)**2*weights) for p in wc))
    P=float(np.mean(w2*a));H=P-nu*D;F=H/Z**2
    for p,q in ((Z,row['Z']),(E,row['E']),(P,row['P']),(nu*D,row['D'])):
        np.testing.assert_allclose(p,q,rtol=2e-8,atol=2e-9)
    rot=[fft(u[i-2]*w[i-1]-u[i-1]*w[i-2]) for i in range(3)];del u
    kp=dot(k,rot)/safe;N=[x-j*kp for x,j in zip(rot,k)]
    for p in N:p[0,0,0]=0
    nn=ip(N,N);npj=ip([p*cut for p in N],[p*cut for p in N]);Vt=[p*cut-nu*k2*u for p,u in zip(N,v)]
    m2=ip([k2*u-Z/E*u-p/(2*nu) for u,p in zip(v,N)],[k2*u-Z/E*u-p/(2*nu) for u,p in zip(v,N)])
    Sg=H+2*nu*Z*Z/E
    np.testing.assert_allclose(nn/(4*nu)-nu*m2,Sg,rtol=1e-8,atol=1e-8)
    full_t=[p-nu*k2*u for p,u in zip(N,v)]
    del N,rot,kp
    turn=dot(sx,sx)-a*a
    press_src=sum((1 if i<3 else 2)*s*s for i,s in enumerate(S))-.5*w2
    ph=fft(press_src)/safe; del press_src
    hp=np.zeros_like(r)
    for i,j in SLOTS:hp+=(1 if i==j else 2)*x[i]*x[j]*inv(-k[i]*k[j]*ph)
    W2=float(np.mean(w2*ap**2));W2m=float(np.mean(w2*np.minimum(a,0)**2))
    W3=float(np.mean(w2*ap**3));W4=float(np.mean(w2*ap**4))
    turn3=float(np.mean(w2*ap**2*turn));hp3=float(np.mean(w2*ap**2*hp))
    turn0=float(np.mean(w2*turn));hp0=float(np.mean(w2*hp))
    Hess=[0.,0.,0.]
    for kj in k:
        dw=[inv(1j*kj*p) for p in wc];dS=[inv(1j*kj*p) for p in Sc];dx=mv(dS,x)
        q1=r*dot(x,dx)+2*dot(dw,sx);s1=2*dot(x,dw);dw2=dot(dw,dw)
        Hess[0]+=float(np.mean(6*ap*(q1-ap*s1)**2))
        Hess[1]+=float(np.mean(6*ap**2*dot(dw,mv(S,dw))-4*ap**3*dw2))
        Hess[2]+=float(np.mean(12*ap**2*r*dot(dw,dx)))
    def direct(wt,St):
        qdot=2*r*dot(wt,sx)+w2*dot(x,mv(St,x));rd=2*r*dot(x,wt)
        return float(np.mean(3*ap**2*qdot-2*ap**3*rd))
    projected=direct(list(map(inv,om(Vt))),list(map(inv,strain(Vt))))
    full_direct=direct(list(map(inv,om(full_t))),list(map(inv,strain(full_t))))
    visc_h=-nu*sum(Hess);visc_lap=direct([inv(-nu*k2*p) for p in wc],[inv(-nu*k2*p) for p in Sc])
    recon=-W4+3*(turn3-hp3)+visc_h
    Vp=2*float(np.mean(r*dot([inv(-k2*p) for p in wc],sx)))+float(np.mean(w2*dot(x,mv([inv(-k2*p) for p in Sc],x))))
    L=float(sum(np.sum(k2*k2*abs(p)**2*weights) for p in wc))
    K=(W3/2)**(1/3)/M**(4/3) if W3>0 else 0.
    q=Z/M;Q=q**(4/3);loss=K*W4/(3*Z*W3) if W3>0 else 0.
    assert Q*W2/Z**3<=6*loss+1e-10
    return dict(n_readout=m,E=E,Z=Z,M=M,P=P,D=D,H=H,F=F,Sg=Sg,normalized_penalty=-2*F**2,N2=nn,N2_projected=npj,m2=m2,
        W2=W2,W2minus=W2m,W3=W3,W4=W4,K=K,record_weight=Q,loss_K=loss,favorable_weighted=Q*W2/Z**3,
        handover_slack=6*loss-Q*W2/Z**3,turn_0=turn0,pressure_0=hp0,turn_3=turn3,pressure_3=hp3,
        visc_K_gradient=-nu*Hess[0],visc_K_curvature=-nu*Hess[1],visc_K_cross=-nu*Hess[2],visc_K_hessian=visc_h,visc_K_lap=visc_lap,
        Pprime_full=W2+W2m+turn0-hp0+nu*Vp,Pprime_projected=row['Pdot'],Pprime_visc=nu*Vp,Dprime_projected=row['Ddot']/nu,
        Dprime_nl_projected=row['Ddot']/nu+2*nu*L,Dprime_visc=-2*nu*L,
        G_D_recovery=2*nu**2*L,W3prime_full=full_direct,W3prime_full_reconstructed=recon,W3prime_projected=projected,
        W3prime_full_reconstruction_defect=full_direct-recon,W3prime_full_minus_projected=full_direct-projected,visc_quadrature_defect=visc_h-visc_lap,tail_enstrophy=float(sum(np.sum(abs(p)**2*weights*cut*((abs(k[0])>=.8*b)|(abs(k[1])>=.8*b)|(abs(k[2])>=.8*b))) for p in wc)/(2*Z)))

