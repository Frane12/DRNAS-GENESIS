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
p.add_argument('--T',type=float,default=2.)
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
rows=[]; events=[]; t=0.; step=0
def diagnostics(U,C,t):
    W=curl(U); u=ir(U);w=ir(W);R=rhs(U);ut=ir(R);wt=ir(curl(R))
    e=.5*np.sum(u*u,axis=0);z=.5*np.sum(w*w,axis=0)
    et=np.sum(u*ut,axis=0);zt=np.sum(w*wt,axis=0)
    gu=np.array([ir(1j*K[j]*U) for j in range(3)])
    gw=np.array([ir(1j*K[j]*W) for j in range(3)])
    d=nu*np.sum(gu*gu,axis=(0,1)); diss=nu*np.sum(gw*gw,axis=(0,1))
    prod=sum(w[j]*np.sum(w*gu[j],axis=0) for j in range(3))
    # Rotational pressure Pi=p+e; grad Pi=gradient part of u cross omega.
    h=ft(cross(u,w)); ph=-1j*sum(K[j]*h[j] for j in range(3))/safe;ph[0,0,0]=0
    pressure=ir(ph)-e
    cv=vel(u,C); sigma=.85
    logs=[sum(np.cos(X[j]-c[j])-1 for j in range(3))/sigma**2 for c in C]
    raw=np.array([np.exp(l) for l in logs]+[np.full(e.shape,.06)])
    weights=raw/raw.sum(axis=0)
    del raw,logs
    lg=np.array([[np.broadcast_to(-np.sin(X[j]-c[j])/sigma**2,e.shape) for j in range(3)] for c in C])
    lg=np.concatenate([lg,np.zeros((1,3,*e.shape))])
    lt=np.array([-sum(lg[i,j]*cv[i,j] for j in range(3)) for i in range(6)]+[np.zeros_like(e)])
    grad=weights[:,None]*(lg-np.sum(weights[:,None]*lg,axis=0))
    mdot=weights*(lt-np.sum(weights*lt,axis=0))
    ge=np.array([np.sum(u*gu[j],axis=0) for j in range(3)])
    gz=np.array([np.sum(w*gw[j],axis=0) for j in range(3)])
    Je=(e+pressure)*u-nu*ge; Jz=z*u-nu*gz
    m=[]
    for i in range(7):
        b=weights[i]
        # pair flux j->i, including pressure, viscosity and moving partition
        te=sum(avg(np.sum((weights[j]*grad[i]-b*grad[j])*Je,axis=0)) + avg((weights[j]*mdot[i]-b*mdot[j])*e) for j in range(7) if i!=j)
        za=avg(np.sum(grad[i]*z*u,axis=0)); zd=avg(np.sum(grad[i]*(-nu*gz),axis=0)); zm=avg(mdot[i]*z)
        tz=za+zd+zm
        loc=dict(t=t,region=i+1,E=avg(b*e),Z=avg(b*z),P=avg(b*prod),D=avg(b*d),nuQ=avg(b*diss),E_dot=avg(b*et+mdot[i]*e),Z_dot=avg(b*zt+mdot[i]*z),energy_transfer=te,enstrophy_transfer=tz)
        loc['Z_advection']=za;loc['Z_diffusion']=zd;loc['Z_mask_motion']=zm
        loc['pressure_transfer']=avg(np.sum(grad[i]*pressure*u,axis=0))
        loc['pressure_rms']=np.sqrt(avg(b*pressure**2)/max(avg(b),1e-30))
        loc['omega_rms']=np.sqrt(2*loc['Z']/max(avg(b),1e-30))
        loc['radius_rms']=np.sqrt(avg(b*z*sum(np.arctan2(np.sin(X[j]-C[i,j]),np.cos(X[j]-C[i,j]))**2 for j in range(3)))/max(loc['Z'],1e-30)) if i<6 else 0.
        loc['E_defect']=loc['E_dot']+loc['D']-te
        loc['Z_defect']=loc['Z_dot']-loc['P']+loc['nuQ']-tz
        m.append(loc)
    g=dict(t=t,region=0,E=avg(e),Z=avg(z),P=avg(prod),D=avg(d),nuQ=avg(diss),E_dot=avg(et),Z_dot=avg(zt),energy_transfer=0.,enstrophy_transfer=0.)
    g['Z_advection']=0.;g['Z_diffusion']=0.;g['Z_mask_motion']=0.
    g['pressure_transfer']=0.;g['pressure_rms']=np.sqrt(avg(pressure**2));g['omega_rms']=np.sqrt(2*g['Z']);g['radius_rms']=0.
    g['E_defect']=g['E_dot']+g['D'];g['Z_defect']=g['Z_dot']-g['P']+g['nuQ']
    m.insert(0,g)
    pairs=[]
    for i in range(7):
        for j in range(i+1,7):
            T=avg(np.sum((weights[j]*grad[i]-weights[i]*grad[j])*Je,axis=0)+(weights[j]*mdot[i]-weights[i]*mdot[j])*e)
            pairs.append(dict(t=t,receiver=i+1,donor=j+1,T=T))
    return m,pairs
def interp_event(t0,t1,v0,v1):
    return t0+(t1-t0)*abs(v0)/(abs(v0)+abs(v1)) if v0!=v1 else t1
def write(name,data):
    if data:
        with (out/name).open('w') as f:
            wr=csv.DictWriter(f,fieldnames=list(data[0]));wr.writeheader();wr.writerows(data)
spectral=[]
weight=np.ones(N//2+1);weight[1:-1]=2
pairs=[];centers=[]; next_sample=0.; sample=.01; max_cfl=0.
while True:
    if t+1e-10>=next_sample or t>=a.T-1e-10:
        m,ps=diagnostics(U,C,t); pairs.extend(ps)
        power=np.sum(abs(U)**2,axis=0)*weight
        high=q>=(N/4)**2
        tailE=float(np.sum(power*high)/max(np.sum(power),1e-300))
        tailZ=float(np.sum(q*power*high)/max(np.sum(q*power),1e-300))
        tailQ=float(np.sum(q*q*power*high)/max(np.sum(q*q*power),1e-300))
        spectral.append(dict(t=t,tailE=tailE,tailZ=tailZ,tailQ=tailQ,omega_max=float(np.max(np.sqrt(np.sum(ir(curl(U))**2,axis=0))))))
        write('spectral.csv',spectral)
        for i,c in enumerate(C):centers.append(dict(t=t,seed=i+1,x=c[0],y=c[1],z=c[2]))
        if rows:
            for prev,cur in zip(rows[-8:],m):
                for key in ['E_dot','Z_dot','energy_transfer']:
                    v0,v1=prev[key],cur[key]
                    if (v0>0 and v1<=0) or (v0<0 and v1>=0):
                        events.append(dict(t=interp_event(prev['t'],t,v0,v1),region=cur['region'],kind=key,direction='positive_to_nonpositive' if v0>0 else 'negative_to_nonnegative'))
        rows.extend(m)
        print('sample',t,'E',m[0]['E'],'Z',m[0]['Z'],'F',m[0]['Z_dot'],'local Zdot',[round(v['Z_dot'],5) for v in m[1:7]],flush=True)
        write('trace.csv',rows);write('pair_flux.csv',pairs);write('events.csv',events);write('centers.csv',centers)
        next_sample+=sample
    if t>=a.T-1e-10:break
    u=ir(U); speed=sum(np.max(abs(v)) for v in u)
    h=min(a.dt,.55*dx/max(speed,1e-12),.5/(nu*np.max(q[mask])),a.T-t,next_sample-t)
    max_cfl=max(max_cfl,h*speed/dx)
    r1=rhs(U); c1=vel(u,C)
    v=U+h*r1/2; c=C+h*c1/2; r2=rhs(v);c2=vel(ir(v),c%(2*np.pi))
    v=U+h*r2/2; c=C+h*c2/2;r3=rhs(v);c3=vel(ir(v),c%(2*np.pi))
    v=U+h*r3; c=C+h*c3;r4=rhs(v);c4=vel(ir(v),c%(2*np.pi))
    U=project(U+h*(r1+2*r2+2*r3+r4)/6); C=(C+h*(c1+2*c2+2*c3+c4)/6)%(2*np.pi)
    t+=h;step+=1
    if not np.all(np.isfinite(U)):raise RuntimeError('nonfinite')
global_rows=rows[::8]
# Detect sampled extrema of growth rates and production, without imposed ordering.
for i in range(8):
    series=rows[i::8]
    for b,c,d in zip(series,series[1:],series[2:]):
        for key in ['Z_dot','P','nuQ']:
            if c[key]>b[key] and c[key]>=d[key] or c[key]<b[key] and c[key]<=d[key]:
                events.append(dict(t=c['t'],region=i,kind=key+'_sample_extremum',direction='max' if c[key]>b[key] else 'min'))
events.sort(key=lambda e:e['t']);write('events.csv',events)
turns=[e for e in events if e['kind']=='Z_dot']
print('TURNOVERS',json.dumps(turns),flush=True)
print('SPECTRAL_MAX',json.dumps({k:max(row[k] for row in spectral) for k in ('tailE','tailZ','tailQ','omega_max')}),flush=True)
summary=dict(N=N,nu=nu,T=t,steps=step,max_cfl=float(max_cfl),E0=global_rows[0]['E'],Efinal=global_rows[-1]['E'],Z0=global_rows[0]['Z'],Zfinal=global_rows[-1]['Z'],events=len(events),max_energy_defect=max(abs(v['E_defect']) for v in rows),max_enstrophy_defect=max(abs(v['Z_defect']) for v in rows),reference_256_peak=.7587901628291465,scope='periodic Galerkin; six initial swirl seeds; moving soft regions not certified vortex identities; no R3 claim')
(out/'summary.json').write_text(json.dumps(summary,indent=2));np.save(out/'final.npy',U);print(json.dumps(summary),flush=True)
