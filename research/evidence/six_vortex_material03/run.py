"""Six localized initial swirl seeds, one full periodic NS velocity field.
Moving soft regions are diagnostics, not identities of persistent vortex tubes.
No forcing, no prescribed turnover, no R3 proof."""
import argparse,csv,json
from pathlib import Path
import numpy as np
from scipy import fft
from scipy.ndimage import map_coordinates
p=argparse.ArgumentParser()
p.add_argument('--n',type=int,default=96)
p.add_argument('--dt',type=float,default=.001)
p.add_argument('--nu',type=float,default=.08)
p.add_argument('--T',type=float,default=1.30)
p.add_argument('--seed-time',type=float,default=.90)
p.add_argument('--out',default='six-output')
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
directions/=np.linalg.norm(directions,axis=1)[:,None]
A=np.zeros((3,N,N,N))
for c,d,amp in zip(C,directions,[1.,-.9,1.1,.8,-1.2,1.]):
    g=np.exp(sum(np.cos(X[j]-c[j])-1 for j in range(3))/.65**2)
    A+=amp*d[:,None,None,None]*g
U=project(curl(ft(A))); del A
U*=np.sqrt(12.36/(.5*avg(np.sum(ir(U)**2,axis=0))))
initial_C=C.copy()

# Same full field as SIX-VORTEX02; independent diagnostic for V6.
# Markers follow the velocity, not vortex-line identities in viscous flow.
def periodic_delta(x,y): return (x-y+np.pi)%(2*np.pi)-np.pi
def sample_field(v,C): return vel(v,C)
def weights(C):
    raw=[np.exp(sum(np.cos(X[j]-c[j])-1 for j in range(3))/.85**2) for c in C[:6]]
    return raw[5]/(sum(raw)+.06)
def write(name,data):
    if data:
        with (out/name).open('w') as f:
            wr=csv.DictWriter(f,fieldnames=list(data[0]));wr.writeheader();wr.writerows(data)
rows=[]; markers=[]; seed_centers=None; base=None
weight=np.ones(N//2+1);weight[1:-1]=2
t=0.;next_sample=0.;step=0;max_cfl=0.
while True:
    if t+1e-10>=next_sample or t>=a.T-1e-10:
        W=curl(U);u=ir(U);w=ir(W);z=.5*np.sum(w*w,axis=0);e=.5*np.sum(u*u,axis=0)
        E=avg(e); Z=avg(z)
        R=rhs(U);wt=ir(curl(R));zt=np.sum(w*wt,axis=0)
        power=np.sum(abs(U)**2,axis=0)*weight
        tailQ=float(np.sum(q*q*power*(q>=(N/4)**2))/max(np.sum(q*q*power),1e-300))
        b=weights(C)
        if seed_centers is None and t+1e-10>=a.seed_time:
            seed_centers=C[:6].copy()
            # Local maximum in a declared one-unit ball; separate from advected seed center.
            dist=sum(periodic_delta(X[j],C[5,j])**2 for j in range(3))
            idx=np.unravel_index(np.argmax(np.where(dist<=1,z,-1)),z.shape)
            peak=np.array(idx)*dx
            offsets=np.array([[i,j,k] for i in [-.16,0,.16] for j in [-.16,0,.16] for k in [-.16,0,.16]])
            C=np.vstack([C,(peak+offsets)%(2*np.pi),peak,C[5]])
            base=sample_field(w,C[6:]);base=.5*np.sum(base*base,axis=1)
            np.save(out/'seed_state.npy',U)
            print('SEED',t,'center',seed_centers[5].tolist(),'peak',peak.tolist(),flush=True)
        if seed_centers is not None:
            fixed=weights(seed_centers)
            M=C[6:]; us=sample_field(u,M); ws=sample_field(w,M); wts=sample_field(wt,M)
            # Material stretching, viscous term, actual projected derivative.
            stretch=np.zeros_like(ws); adv=np.zeros_like(ws)
            for j in range(3):
                du=sample_field(ir(1j*K[j]*U),M)
                dw=sample_field(ir(1j*K[j]*W),M)
                stretch+=ws[:,j,None]*du;adv+=us[:,j,None]*dw
            lap=sample_field(ir(-q*W),M)
            m=.5*np.sum(ws*ws,axis=1); mat=np.sum(ws*(wts+adv),axis=1)
            ps=np.sum(ws*stretch,axis=1); ds=nu*np.sum(ws*lap,axis=1)
            for i in range(len(M)):
                markers.append(dict(t=t,id=i,x=M[i,0],y=M[i,1],z=M[i,2],omega2half=m[i],ratio=m[i]/max(base[i],1e-300),material_rate=mat[i],stretch=ps[i],diffusion=ds[i],defect=mat[i]-ps[i]-ds[i]))
            dist=sum(periodic_delta(X[j],C[5,j])**2 for j in range(3))
            idx=np.unravel_index(np.argmax(np.where(dist<=1,z,-1)),z.shape)
            peak=np.array(idx)*dx
            rec=dict(t=t,E=E,Z=Z,F=avg(zt),Z6_moving=avg(b*z),Z6_fixed=avg(fixed*z),marker_median_ratio=float(np.median(m[:27]/np.maximum(base[:27],1e-300))),marker_max_ratio=float(np.max(m[:27]/np.maximum(base[:27],1e-300))),marker_growth_count=int(np.sum(mat[:27]>0)),marker_positive_stretch_diff_count=int(np.sum((ps+ds)[:27]>0)),marker_mean_defect=float(np.mean(abs(mat[:27]-ps[:27]-ds[:27]))),peak_omega=float(np.sqrt(2*z[idx])),peak_x=peak[0],peak_y=peak[1],peak_z=peak[2],center_x=C[5,0],center_y=C[5,1],center_z=C[5,2],tailQ=tailQ)
            rows.append(rec);write('material.csv',markers);write('regional.csv',rows)
            print('TRACK',json.dumps(rec),flush=True)
        elif step%50==0:
            print('PRE',t,E,Z,avg(zt),tailQ,flush=True)
        del W,u,w,z,e,R,wt,zt,power,b
        next_sample+=.01
    if t>=a.T-1e-10:break
    u=ir(U);speed=sum(np.max(abs(v)) for v in u)
    h=min(a.dt,.55*dx/max(speed,1e-12),.5/(nu*np.max(q[mask])),a.T-t,next_sample-t)
    max_cfl=max(max_cfl,h*speed/dx)
    r1=rhs(U);c1=vel(u,C)
    v=U+h*r1/2;c=C+h*c1/2;r2=rhs(v);c2=vel(ir(v),c%(2*np.pi))
    v=U+h*r2/2;c=C+h*c2/2;r3=rhs(v);c3=vel(ir(v),c%(2*np.pi))
    v=U+h*r3;c=C+h*c3;r4=rhs(v);c4=vel(ir(v),c%(2*np.pi))
    U=project(U+h*(r1+2*r2+2*r3+r4)/6);C=(C+h*(c1+2*c2+2*c3+c4)/6)%(2*np.pi)
    t+=h;step+=1
    if not np.all(np.isfinite(U)):raise RuntimeError('nonfinite')
assert rows and markers
summary=dict(N=N,nu=nu,T=t,steps=step,seed_time=a.seed_time,max_cfl=float(max_cfl),samples=len(rows),markers_per_sample=len(C)-6,max_tailQ=max(r['tailQ'] for r in rows),scope='periodic Galerkin; material marker and fixed/moving region diagnostics, not persistent vortex identification or R3 proof')
(out/'summary.json').write_text(json.dumps(summary,indent=2));np.save(out/'final.npy',U);print('SUMMARY',json.dumps(summary),flush=True)
