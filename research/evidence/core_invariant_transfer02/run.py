"""Six localized initial swirl seeds, one full periodic NS velocity field.
Moving soft regions are diagnostics, not identities of persistent vortex tubes.
No forcing, no prescribed turnover, no R3 proof.
Invariant strain spectral budget, vortex-axis transverse strain and antisymmetric regional enstrophy flux.
The masks are a soft partition, not individually identified vortex tubes. No continuum or causal proof."""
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

# Diagnostic split; no modification to the NS RHS.
# At exact zero grid nodes use a separate unclassified gradient remainder.
def write(name,data):
    if data:
        with (out/name).open('w') as f:
            wr=csv.DictWriter(f,fieldnames=list(data[0]));wr.writeheader();wr.writerows(data)
def losses(U,C,t):
    W=curl(U);w=ir(W);u=ir(U);R=rhs(U);wt=ir(curl(R))
    m2=np.sum(w*w,axis=0);m=np.sqrt(m2);z=.5*m2
    xi=np.divide(w,m[None],out=np.zeros_like(w),where=m[None]>0)
    zero=m==0
    P=np.zeros_like(m);Q=np.zeros_like(m);Dmag=np.zeros_like(m);Ddir=np.zeros_like(m);Dzero=np.zeros_like(m)
    axial=np.zeros_like(m);bend=np.zeros_like(w);gz=np.empty_like(w)
    gu=np.array([ir(1j*K[j]*U) for j in range(3)])
    for j in range(3):
        dw=ir(1j*K[j]*W)
        dm=np.sum(xi*dw,axis=0)
        transverse=dw-xi*dm
        d2=np.sum(dw*dw,axis=0)
        Q+=d2;Dmag+=dm*dm
        Ddir+=np.where(zero,0,np.sum(transverse*transverse,axis=0))
        Dzero+=np.where(zero,d2,0)
        axial+=xi[j]*dm;bend+=xi[j]*transverse
        gz[j]=np.sum(w*dw,axis=0)
        P+=w[j]*np.sum(w*gu[j],axis=0)
    Dax=axial*axial;Dtr=Dmag-Dax;Dcurv=np.sum(bend*bend,axis=0)
    # gu[j,i] = partial_j u_i; P_ij = omega_i omega_j partial_j u_i.
    axes='xyz'
    terms={(i,j):w[i]*w[j]*gu[j,i] for i in range(3) for j in range(3)}
    pairs={(i,j):terms[i,j]+terms[j,i] for i in range(3) for j in range(i+1,3)}
    diag=sum(terms[i,i] for i in range(3))
    off=sum(pairs.values())
    pos=np.maximum(off,0); neg=np.minimum(off,0)
    # This split depends on the fixed laboratory axes; the sum P does not.
    S=.5*(gu+gu.swapaxes(0,1));del gu
    sx=np.einsum('ij...,j...->i...',S,xi)
    axial_s=np.sum(xi*sx,axis=0)
    perp=np.sqrt(np.sum((sx-xi*axial_s)**2,axis=0))
    shear_axis=m2*perp
    del sx,perp
    ss=S.reshape(3,3,-1).transpose(2,0,1);mx=np.empty(N**3)
    ep=np.empty(N**3);en=np.empty(N**3)
    wf=w.reshape(3,-1).T
    for k0 in range(0,N**3,32768):
        sl=slice(k0,min(k0+32768,N**3))
        lam,V=np.linalg.eigh(ss[sl])
        proj=np.einsum('nij,ni->nj',V,wf[sl])**2
        mx[sl]=lam[:,2]
        ep[sl]=np.sum(np.maximum(lam,0)*proj,axis=1)
        en[sl]=np.sum(np.minimum(lam,0)*proj,axis=1)
    ep=ep.reshape(m.shape);en=en.reshape(m.shape)
    del S,ss,wf
    capacity=m2*mx.reshape(m.shape);gap=capacity-P
    rate=np.sum(w*wt,axis=0);del wt
    # Difference between projected discrete evolution and the unprojected pointwise balance.
    lapw=ir(-q*W)
    proj_res=rate-P+np.sum(u*gz,axis=0)-nu*np.sum(w*lapw,axis=0)
    del lapw
    e=.5*np.sum(u*u,axis=0)
    raw=np.array([np.exp(sum(np.cos(X[j]-c[j])-1 for j in range(3))/.85**2) for c in C]+[np.full(m.shape,.06)])
    weights=raw/raw.sum(axis=0);del raw
    cv=vel(u,C)
    # Derivatives of normalized moving masks, separately for advection, diffusion and motion.
    Ja=np.zeros_like(weights);Jd=np.zeros_like(weights);Jm=np.zeros_like(weights)
    Aij=np.zeros((7,7));Dij=np.zeros((7,7));Mij=np.zeros((7,7))
    for j in range(3):
        l=np.array([np.broadcast_to(-np.sin(X[j]-c[j])/.85**2,m.shape) for c in C]+[np.zeros_like(m)])
        g=weights*(l-np.sum(weights*l,axis=0))
        ltime=-l*np.r_[cv[:,j],0.][:,None,None,None]
        mdot=weights*(ltime-np.sum(weights*ltime,axis=0))
        Ja+=g*(z*u[j]);Jd+=g*(-nu*gz[j]);Jm+=mdot*z
        # Incoming i from j: b_j grad b_i - b_i grad b_j.
        # Sum over j gives grad b_i because sum b_j=1.
        az=z*u[j];dz=-nu*gz[j]
        for ii in range(7):
            for jj in range(ii+1,7):
                bb=weights[ii]*weights[jj]
                gg=bb*(l[ii]-l[jj])
                aa=avg(gg*az);dd=avg(gg*dz)
                mm=avg(bb*(ltime[ii]-ltime[jj])*z)
                Aij[ii,jj]+=aa;Aij[jj,ii]-=aa
                Dij[ii,jj]+=dd;Dij[jj,ii]-=dd
                Mij[ii,jj]+=mm;Mij[jj,ii]-=mm
    weight=np.ones(N//2+1);weight[1:-1]=2
    power=np.sum(abs(U)**2,axis=0)*weight
    tailQ=float(np.sum(q*q*power*(q>=(N/4)**2))/max(np.sum(q*q*power),1e-300))
    rows=[]
    for i in range(8):
        if i==0:
            b=1.;adv=diff=motion=0.
        else:
            b=weights[i-1];adv=avg(Ja[i-1]);diff=avg(Jd[i-1]);motion=avg(Jm[i-1])
        Z=avg(b*z);F=avg(b*rate)+motion
        cap=avg(b*capacity);geo=avg(b*gap);prod=avg(b*P)
        dm=nu*avg(b*Dmag);dd=nu*avg(b*Ddir);dz=nu*avg(b*Dzero);dq=nu*avg(b*Q)
        d_ax=nu*avg(b*Dax);d_tr=nu*avg(b*Dtr);d_curve=nu*avg(b*Dcurv)
        transport=adv+diff+motion
        rec=dict(t=t,region=i,E=avg(b*e),Z=Z,F=F,capacity=cap,geometry_deficit=geo,P=prod,
                 Dmag=dm,Ddir=dd,Dzero=dz,nuQ=dq,Dax=d_ax,Dtrans=d_tr,Dcurvature=d_curve,
                 Ddir_other=dd-d_curve,advection=adv,diffusion=diff,mask_motion=motion,
                 split_defect=dq-dm-dd-dz,production_defect=cap-geo-prod,
                 balance_defect=F-(prod-dq+transport),tailQ=tailQ,
                 zero_fraction=float(np.mean(zero)))
        rec.update(P_diag=avg(b*diag),P_off=avg(b*off),
                   P_off_pos=avg(b*pos),P_off_neg=avg(b*neg),
                   off_neg_Z_fraction=avg(b*z*(off<0))/max(Z,1e-300),
                   off_pos_Z_fraction=avg(b*z*(off>0))/max(Z,1e-300),
                   shear_split_defect=prod-avg(b*diag)-avg(b*off))
        rec.update(P_eigen_pos=avg(b*ep),P_eigen_neg=avg(b*en),
                   P_axis=avg(b*m2*axial_s),axis_transverse_strain=avg(b*shear_axis),
                   eigen_split_defect=prod-avg(b*ep)-avg(b*en),
                   projection_residual=avg(b*proj_res),
                   balance_defect_corrected=F-(prod-dq+transport+avg(b*proj_res)))
        if i==0:
            pa=pd=pm=0.
        else:
            pa=float(Aij[i-1].sum());pd=float(Dij[i-1].sum());pm=float(Mij[i-1].sum())
        rec.update(pair_adv_defect=adv-pa,pair_diff_defect=diff-pd,pair_motion_defect=motion-pm)
        for jj in range(7):
            rec[f'in_adv_from_{jj+1}']=float(Aij[i-1,jj]) if i else 0.
            rec[f'in_diff_from_{jj+1}']=float(Dij[i-1,jj]) if i else 0.
            rec[f'in_motion_from_{jj+1}']=float(Mij[i-1,jj]) if i else 0.
        assert abs(rec['eigen_split_defect'])<1e-10*max(1,abs(prod),abs(rec['P_eigen_pos']),abs(rec['P_eigen_neg']))
        assert abs(prod-rec['P_axis'])<1e-10*max(1,abs(prod),abs(rec['P_eigen_pos']))
        assert max(abs(adv-pa),abs(diff-pd),abs(motion-pm))<1e-9*max(1,abs(adv),abs(diff),abs(motion))
        for (i,j),v in terms.items():
            rec['P_'+axes[i]+axes[j]]=avg(b*v)
        for (i,j),v in pairs.items():
            key='pair_'+axes[i]+axes[j]
            rec[key]=avg(b*v)
            rec[key+'_pos']=avg(b*np.maximum(v,0))
            rec[key+'_neg']=avg(b*np.minimum(v,0))
        assert abs(rec['shear_split_defect'])<1e-10*max(1,abs(prod),abs(rec['P_diag']),abs(rec['P_off']))
        if Z>0:
            rec.update(gamma=-F/Z,gamma_mag=dm/Z,gamma_dir=dd/Z,gamma_geo=geo/Z,
                       gamma_capacity=cap/Z,gamma_zero=dz/Z,gamma_transport=transport/Z)
        else:
            rec.update(gamma=0.,gamma_mag=0.,gamma_dir=0.,gamma_geo=0.,gamma_capacity=0.,gamma_zero=0.,gamma_transport=0.)
        scale=max(1,dq,abs(cap),abs(prod))
        assert abs(rec['split_defect'])<1e-10*scale and abs(rec['production_defect'])<1e-10*scale
        assert min(geo,dm,dd,dz,d_ax,d_tr,d_curve,dd-d_curve)>=-1e-10*scale
        rows.append(rec)
    return rows
rows=[];t=0.;next_sample=0.;step=0;max_cfl=0.
while True:
    if t+1e-10>=next_sample or t>=a.T-1e-10:
        batch=losses(U,C,t);rows.extend(batch);write('losses.csv',rows)
        g=batch[0]
        print('LOSS',json.dumps(g),flush=True)
        next_sample+=a.sample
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
events=[]
for i in range(8):
    series=rows[i::8]
    for b,c in zip(series,series[1:]):
        if b['F']*c['F']<0:
            t0=b['t']+(c['t']-b['t'])*b['F']/(b['F']-c['F'])
            events.append(dict(region=i,t=t0,kind='turnover' if b['F']>0 else 'renewal'))
    for key in ('P_off','P_diag','pair_xy','pair_xz','pair_yz'):
        for b,c in zip(series,series[1:]):
            if b[key]*c[key]<0:
                t0=b['t']+(c['t']-b['t'])*b[key]/(b[key]-c[key])
                events.append(dict(region=i,t=t0,kind=key+('_pos_to_neg' if b[key]>0 else '_neg_to_pos')))
    for key in ('P','nuQ','Dmag','Ddir','geometry_deficit','capacity','Dcurvature'):
        for b,c,d in zip(series,series[1:],series[2:]):
            if c[key]>b[key] and c[key]>=d[key]:events.append(dict(region=i,t=c['t'],kind=key+'_sample_peak'))
events.sort(key=lambda x:x['t']);write('events.csv',events)
g=rows[::8]
summary=dict(N=N,nu=nu,T=t,steps=step,max_cfl=float(max_cfl),samples=len(g),
             max_tailQ=max(v['tailQ'] for v in g),
             max_global_balance_defect=max(abs(v['balance_defect']) for v in g),
             max_regional_balance_defect=max(abs(v['balance_defect']) for v in rows),
             max_split_defect=max(abs(v['split_defect']) for v in rows),
             max_shear_split_defect=max(abs(v['shear_split_defect']) for v in rows),
             global_turnovers=[v for v in events if v['region']==0 and v['kind']=='turnover'],
             global_shear_sign_changes=[v for v in events if v['region']==0 and 'pos_to_neg' in v['kind']],
             regional_turnovers=[v for v in events if v['kind']=='turnover'],
             max_eigen_split_defect=max(abs(v['eigen_split_defect']) for v in rows),
             max_corrected_regional_defect=max(abs(v['balance_defect_corrected']) for v in rows),
             max_projection_residual=max(abs(v['projection_residual']) for v in rows),
             max_pair_defect=max(abs(v[k]) for v in rows for k in ('pair_adv_defect','pair_diff_defect','pair_motion_defect')),
             scope='same six-seed periodic Galerkin trajectory; rotation-invariant local strain diagnostics; antisymmetric soft-region enstrophy transport; not vortex identities or causal proof')
(out/'summary.json').write_text(json.dumps(summary,indent=2));print('SUMMARY',json.dumps(summary),flush=True)
