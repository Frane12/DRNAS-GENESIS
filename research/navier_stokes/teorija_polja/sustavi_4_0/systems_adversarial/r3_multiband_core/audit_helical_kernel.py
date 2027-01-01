"""Independent numerical audit of exact projected helical pair identity and bounds."""
import numpy as np
rng=np.random.default_rng(20270101)
N=100000
n=rng.normal(size=(N,3));n/=np.linalg.norm(n,axis=1)[:,None]
m=rng.normal(size=(N,3));m/=np.linalg.norm(m,axis=1)[:,None]
z=np.cross(n,m);sin=np.linalg.norm(z,axis=1);z/=sin[:,None]
ct=np.einsum("ni,ni->n",n,m)
r=np.exp(rng.uniform(-10,10,N));s=np.exp(rng.uniform(-10,10,N))
k=r[:,None]*n+s[:,None]*m;h=np.linalg.norm(k,axis=1);e=k/h[:,None]
tp=np.cross(z,n);tq=np.cross(z,m)
for sigma,tau in [(1,1),(1,-1),(-1,1),(-1,-1)]:
    a=(tp+1j*sigma*z)/np.sqrt(2);b=(tq+1j*tau*z)/np.sqrt(2)
    xx=np.cross(a,b);proj=xx-e*np.einsum("ni,ni->n",e,xx)[:,None];actual=np.linalg.norm(proj,axis=1)
    theorem=sin/2*np.sqrt(1+(sigma*r+tau*s)**2/h**2)
    err=np.max(abs(actual-theorem));assert err<1e-10
    mixed=abs(tau*s-sigma*r)/h*actual
    # This is the cross term (both orientations), not the same-component 1/2.
    assert np.max(mixed-1)<1e-10
    if sigma!=tau:
        bd=(r+s)/(2*np.sqrt(r*s))*np.sqrt((1-ct)/2)
        assert np.max(mixed-np.minimum(1,bd))<1e-10
    else:
        bd=abs(s-r)/h
        assert np.max(mixed-bd)<1e-10
    print(sigma,tau,"projected cross max abs error",err)
# Independent shell conditional radial spread inequality test for atomic radii.
for _ in range(1000):
    rad=rng.uniform(1,2,100);mass=rng.random(100);mass/=mass.sum()
    assert np.sum(abs(rad[:,None]-rad)*mass[:,None]*mass)<=.5+1e-14
print("400000 pair checks, 1000 radial spread checks PASS")
