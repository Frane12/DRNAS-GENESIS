"""Research diagnostics: disjoint periodic connected components of vorticity excursion sets; not physical vortex identities or R3 certification."""
import argparse,csv,json
from pathlib import Path
import numpy as np
from scipy import fft
from scipy.ndimage import map_coordinates
p=argparse.ArgumentParser()
p.add_argument('--n',type=int,default=96)
p.add_argument('--dt',type=float,default=.001)
p.add_argument('--nu',type=float,default=.08)
p.add_argument('--T',type=float,default=1.5)
p.add_argument('--sample',type=float,default=.02)
p.add_argument('--out',default='packet-output')
p.add_argument('--seeds',type=int,choices=[6,10],default=6)
a=p.parse_args()
N=a.n; nu=a.nu; assert nu>0; dx=2*np.pi/N; out=Path(a.out);out.mkdir(exist_ok=True,parents=True)
x=np.arange(N)*dx
X=[x[:,None,None],x[None,:,None],x[None,None,:]]
k=fft.fftfreq(N,1/N); K=[k[:,None,None],k[None,:,None],fft.rfftfreq(N,1/N)[None,None,:]]
q=sum(v*v for v in K); safe=np.where(q>0,q,1)
mask=np.logical_and.reduce(np.broadcast_arrays(*[abs(v)<N/3 for v in K]))
def ft(v):return fft.rfftn(v,axes=(-3,-2,-1),workers=2)
def ir(v):return fft.irfftn(v,s=(N,N,N),axes=(-3,-2,-1),workers=2)
def project(v):
    v=v.copy(); d=sum(K[i]*v[i] for i in range(3))/safe
    for i in range(3):v[i]-=K[i]*d
    return v*mask
def curl(v):return np.array([1j*(K[(i+1)%3]*v[(i+2)%3]-K[(i+2)%3]*v[(i+1)%3]) for i in range(3)])
def cross(u,w):return np.array([u[(i+1)%3]*w[(i+2)%3]-u[(i+2)%3]*w[(i+1)%3] for i in range(3)])
def rhs(U):
    u=ir(U);w=ir(curl(U))
    return project(ft(cross(u,w)))-nu*q*U
def vel(u,C):
    return np.array([map_coordinates(v,(C/dx).T,order=1,mode='grid-wrap') for v in u]).T
def avg(x):return float(np.mean(x))
C=np.array([[1.1,1.3,1.5],[3.1,1.1,2.1],[5.,1.8,4.4],[1.5,4.5,4.2],[3.5,4.2,1.2],[5.2,4.8,2.9]])
directions=np.array([[1.,0,0],[0,1,1],[0,0,-1],[1,-1,0],[0,1,0],[-1,0,1]])
amps=[1.,-.9,1.1,.8,-1.2,1.]
if a.seeds==10:
    C=np.vstack([C,[[2.1,2.9,3.8],[5.7,3.2,1.3],[.6,5.6,5.4],[3.6,.6,5.5]]])
    directions=np.vstack([directions,[[1.,1.,-1.],[-1.,0.,1.],[0.,-1.,1.],[1.,-1.,1.]]])
    amps+= [.7,-.85,.9,-.65]
directions/=np.linalg.norm(directions,axis=1)[:,None]
A=np.zeros((3,N,N,N))
for c,d,amp in zip(C,directions,amps):
    g=np.exp(sum(np.cos(X[j]-c[j])-1 for j in range(3))/.65**2)
    A+=amp*d[:,None,None,None]*g
U=project(curl(ft(A))); del A
U*=np.sqrt(12.36/(.5*avg(np.sum(ir(U)**2,axis=0))))


from scipy.ndimage import label, generate_binary_structure
cell=dx**3; Vbox=(2*np.pi)**3
structure=generate_binary_structure(3,1)
def periodic_labels(active):
    lab,n=label(active,structure=structure)
    parent=np.arange(n+1,dtype=np.int64)
    def root(i):
        while parent[i]!=i:
            parent[i]=parent[parent[i]];i=parent[i]
        return i
    for axis in range(3):
        lo=np.take(lab,0,axis=axis).ravel()
        hi=np.take(lab,-1,axis=axis).ravel()
        good=(lo>0)&(hi>0)&(lo!=hi)
        for i,j in np.unique(np.stack((lo[good],hi[good]),axis=1),axis=0):
            p0,p1=root(i),root(j)
            if p0!=p1:parent[p1]=p0
    roots=np.array([root(i) for i in range(n+1)])
    _,lookup=np.unique(roots,return_inverse=True)
    return lookup[lab],int(lookup.max())
# Verify a component crosses all three periodic faces and is not merged with a separate center.
fixture=np.zeros((8,8,8),bool)
for i in [0,7]:
    for j in [0,7]:
        for k0 in [0,7]: fixture[i,j,k0]=True
fixture[3,3,3]=True
f,n=periodic_labels(fixture)
assert n==2 and f[0,0,0]==f[7,7,7] and f[3,3,3]!=f[0,0,0]
def write(name,data):
    if data:
        with (out/name).open('w',newline='') as fp:
            wr=csv.DictWriter(fp,fieldnames=list(data[0]));wr.writeheader();wr.writerows(data)
Z0=.5*avg(np.sum(ir(curl(U))**2,axis=0))
threshold0=np.sqrt(2*Z0)
def diagnostic(U,t):
    u=ir(U); om=ir(curl(U)); u2=np.sum(u*u,axis=0); om2=np.sum(om*om,axis=0)
    Z=.5*cell*np.sum(om2); E=.5*cell*np.sum(u2); L3=cell*np.sum(u2**1.5)
    L4=cell*np.sum(u2**2); Q=0.
    for j in range(3): Q+=cell*np.sum(ir(1j*K[j]*curl(U))**2)
    wt=ir(curl(rhs(U))); F=cell*np.sum(om*wt)
    weight=np.ones(N//2+1);weight[1:-1]=2
    power=np.sum(abs(U)**2,axis=0)*weight
    tail=float(np.sum(q*q*power*(q>=(N/4)**2))/max(np.sum(q*q*power),1e-300))
    detail=[]; totals=[]
    for alpha in [.5,1.,2.]:
        # Fixed physical threshold for paired resolution tests; not a universal vortex criterion.
        threshold=alpha*threshold0
        lab,n=periodic_labels(om2>threshold**2); flat=lab.ravel()
        cells=np.bincount(flat,minlength=n+1)
        m2=cell*np.bincount(flat,weights=u2.ravel(),minlength=n+1)
        m3=cell*np.bincount(flat,weights=(u2**1.5).ravel(),minlength=n+1)
        m4=cell*np.bincount(flat,weights=(u2**2).ravel(),minlength=n+1)
        z=.5*cell*np.bincount(flat,weights=om2.ravel(),minlength=n+1)
        vol=cell*cells
        ve=np.divide(m2*m2,m4,out=np.zeros_like(m2),where=m4>0)
        B=np.divide(m2*.5,nu**2*np.cbrt(ve),out=np.zeros_like(m2),where=ve>0)
        Bg=np.divide(m2*.5,nu**2*np.cbrt(vol),out=np.zeros_like(m2),where=vol>0)
        upper=np.sqrt(m2*m4)
        assert np.all(ve<=vol+1e-8*np.maximum(1.,vol))
        assert np.all(m3<=upper+1e-8*np.maximum(1.,upper))
        assert abs(.5*m2.sum()-E)<1e-8*max(1.,E)
        assert abs(m3.sum()-L3)<1e-8*max(1.,L3)
        assert abs(z.sum()-Z)<1e-8*max(1.,Z)
        assert abs(vol.sum()-Vbox)<1e-8*Vbox
        assert np.allclose(upper,(2*nu**2*B)**1.5,rtol=1e-10,atol=1e-10)
        for i in range(n+1):
            if cells[i]==0:continue
            detail.append(dict(t=t,alpha=alpha,component=i,background=bool(i==0),cells=int(cells[i]),volume=float(vol[i]),E=float(.5*m2[i]),Z=float(z[i]),Veff=float(ve[i]),Bgeom=float(Bg[i]),Beff=float(B[i]),L3=float(m3[i]),L3upper=float(upper[i])))
        rec=dict(t=t,alpha=alpha,threshold=float(threshold),N=N,seeds=a.seeds,nu=nu,E=float(E),Z=float(Z),F=float(F),Q=float(Q),tailQ=tail,
                 X=n,X64cells=int(np.sum(cells[1:]>=64)),Xphysical01=int(np.sum(vol[1:]>=.1)),
                 X_Bge1=int(np.sum(B[1:]>=1)),occupied=float(vol[1:].sum()),Eactive=float(.5*m2[1:].sum()),
                 Veff_global=float((2*E)**2/L4),Bmax_active=float(B[1:].max(initial=0)),Bmax_geom_active=float(Bg[1:].max(initial=0)),
                 Bbackground=float(B[0]),sum_B32=float(np.sum(B**1.5)),L3=float(L3),L3upper=float(upper.sum()),L3active=float(m3[1:].sum()),
                 Epartition_error=float(abs(.5*m2.sum()-E)),Zpartition_error=float(abs(z.sum()-Z)),L3partition_error=float(abs(m3.sum()-L3)))
        assert np.isfinite(list(rec.values())).all(),rec
        totals.append(rec)
    return totals,detail
rows=[];details=[];t=0.;step=0;next_sample=0.;max_cfl=0.
while True:
    if t+1e-10>=next_sample or t>=a.T-1e-10:
        batch,d=diagnostic(U,t);rows.extend(batch);details.extend(d)
        write('packets.csv',rows);write('components.csv',details)
        for rec in batch:print('PACKET',json.dumps(rec),flush=True)
        next_sample+=a.sample
    if t>=a.T-1e-10:break
    u=ir(U);speed=sum(np.max(abs(v)) for v in u)
    h=min(a.dt,.55*dx/max(speed,1e-12),.5/(nu*np.max(q[mask])),a.T-t,next_sample-t)
    max_cfl=max(max_cfl,h*speed/dx)
    r1=rhs(U);r2=rhs(U+h*r1/2);r3=rhs(U+h*r2/2);r4=rhs(U+h*r3)
    U=project(U+h*(r1+2*r2+2*r3+r4)/6);t+=h;step+=1
    assert np.isfinite(U).all()
summary=dict(N=N,nu=nu,T=t,steps=step,seeds=a.seeds,rows=len(rows),max_cfl=float(max_cfl),max_tailQ=max(v['tailQ'] for v in rows),
             max_Epartition_error=max(v['Epartition_error'] for v in rows),max_L3partition_error=max(v['L3partition_error'] for v in rows),
             scope='finite periodic diagnostics; disjoint excursion components + background; no physical vortex identities, no global R3 proof')
(out/'summary.json').write_text(json.dumps(summary,indent=2));print('SUMMARY',json.dumps(summary),flush=True)
