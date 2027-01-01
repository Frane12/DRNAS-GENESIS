"""Independent algebra/entropy pressure repair inequality check."""
import numpy as np
rng=np.random.default_rng(20270101)
n=20000
A=rng.normal(size=(n,3,3));A-=np.trace(A,axis1=-2,axis2=-1)[:,None,None]*np.eye(3)/3
S=(A+A.transpose(0,2,1))/2;w=np.stack([A[:,2,1]-A[:,1,2],A[:,0,2]-A[:,2,0],A[:,1,0]-A[:,0,1]],axis=-1);m=np.sum(w*w,axis=1)
P=np.einsum("ni,nij,nj->n",w,S,w)
H=rng.normal(size=(n,3,3));H=(H+H.transpose(0,2,1))/2
q=np.trace(A@A,axis1=-2,axis2=-1)
H-=np.trace(H,axis1=-2,axis2=-1)[:,None,None]*np.eye(3)/3;Hdev=H.copy();H-=q[:,None,None]*np.eye(3)/3
eig,E=np.linalg.eigh(S);a=eig[:,-1];eye=np.eye(3)
for tau in [.01,.075,.15,1.,10.]:
    ev=np.exp((eig-a[:,None])/tau);r=ev/ev.sum(1)[:,None];f=a+tau*np.log(ev.sum(1))
    rho=(E*r[:,None,:])@E.transpose(0,2,1)
    gap=m*f-P;recv=w[:,:,None]*w[:,None,:]-m[:,None,None]*rho
    lhs=np.sum(recv*recv,axis=(1,2));rhs=2*m*gap/tau
    assert np.min(rhs-lhs)>-1e-10
    force=np.einsum("nij,nij->n",H,recv);devforce=np.einsum("nij,nij->n",Hdev,recv)
    assert np.max(abs(force-devforce))<1e-10
    rhs2=np.sum(Hdev*Hdev,axis=(1,2))*rhs
    assert np.min(rhs2-force*force)>-1e-9
    # Weighted pool, Cauchy over common receiver.
    W=rng.random(n);c=np.sum(W*force);price=np.sum(W*m*np.sum(Hdev*Hdev,axis=(1,2)));d=np.sum(W*gap)
    assert c*c<=2*d*price/tau+1e-8
    print(tau,"pressure receiver bound min slack",float(np.min(rhs-lhs)), "weighted ratio",float(c*c/(2*d*price/tau)))
print(n*5,"matrix/temperature checks PASS")
