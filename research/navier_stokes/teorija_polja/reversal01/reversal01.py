"""CAPTURE-REVERSAL01: signed local strain/orientation/pressure ledger.
Archive replay only; no time stepping and no continuum regularity claim.
"""
import argparse
import json
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'evidence'/'ADVERSARIAL-REFINEMENT'))
from refine import Grid, fingerprint

def curl_grad(G):
    return np.stack((G[:,2,1]-G[:,1,2],G[:,0,2]-G[:,2,0],G[:,1,0]-G[:,0,1]),axis=1)

def dot(x,y):
    return np.einsum('ni,ni->n',x,y)

def mv(A,x):
    return np.einsum('nij,nj->ni',A,x)

def audit(g,v,nu):
    u,w=g.physical(v)
    r=np.sqrt(np.sum(w*w,axis=0))
    peak=float(r.max())
    if not np.isfinite(peak) or peak<=0: raise ValueError('invalid omega')
    flat=np.flatnonzero(r.ravel()>=.25*peak)
    idx=np.unravel_index(flat,r.shape)
    m=len(flat); R=r[idx]; W=w[(slice(None),)+idx].T
    U=u[(slice(None),)+idx].T; xi=W/R[:,None]
    pidx=int(np.argmax(R))
    peak_grid=list(map(int,np.unravel_index(np.argmax(r),r.shape)))
    # Rotational RHS and pressure on retained modes, with p = P - |u|^2/2.
    N=np.empty_like(v)
    for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]:
        N[i]=g.F(u[j]*w[k]-u[k]*w[j])
    p=(-1j*(g.k[0]*N[0]+g.k[1]*N[1]+g.k[2]*N[2])*g.inv2
       -g.F(.5*np.sum(u*u,axis=0)))*g.mask
    p[0,0,0]=0
    g.project(N)
    del u,w,r
    G=np.empty((m,3,3)); DG=np.empty_like(G)
    VG=np.empty_like(G); HP=np.empty_like(G)
    ADV=np.zeros_like(G)
    def sample(f): return g.inv(f)[idx]
    for i in range(3):
        for j in range(3):
            gh=1j*g.k[j]*v[i]
            G[:,i,j]=sample(gh)
            VG[:,i,j]=sample(-nu*g.k2*gh)
            HP[:,i,j]=sample(-g.k[i]*g.k[j]*p)
            for k in range(3):
                ADV[:,i,j]+=U[:,k]*sample(1j*g.k[k]*gh)
            DG[:,i,j]=sample(1j*g.k[j]*N[i])+VG[:,i,j]+ADV[:,i,j]
    del N,p
    sym=lambda x:.5*(x+x.transpose(0,2,1))
    S=sym(G)
    sx=mv(S,xi); a=dot(xi,sx); perpendicular=sx-a[:,None]*xi
    Dw=curl_grad(DG); visc_w=curl_grad(VG)
    Dxi=(Dw-xi*dot(xi,Dw)[:,None])/R[:,None]
    a_dot=dot(xi,mv(sym(DG),xi))+2*dot(sx,Dxi)
    # Derive the exact retained-field residuals against continuum local budgets.
    grad_res=DG+G@G+HP-VG
    w_res=Dw-mv(S,W)-visc_w
    self_strain=-dot(xi,mv(sym(G@G),xi))
    align=2*dot(perpendicular,perpendicular)
    pressure=-dot(xi,mv(HP,xi))
    visc_strain=dot(xi,mv(sym(VG),xi))
    visc_align=2*dot(perpendicular,visc_w)/R
    proj_strain=dot(xi,mv(sym(grad_res),xi))
    proj_align=2*dot(perpendicular,w_res)/R
    terms=dict(self_strain=self_strain,inviscid_alignment=align,
               nonlinear_combined=self_strain+align,pressure_retained=pressure,
               viscous_strain=visc_strain,viscous_alignment=visc_align,
               projection_strain=proj_strain,projection_alignment=proj_align,
               projected_material_a_dot=a_dot)
    split=self_strain+align+pressure+visc_strain+visc_align+proj_strain+proj_align
    magnitude=1+sum(abs(x) for key,x in terms.items() if key not in ('nonlinear_combined','projected_material_a_dot'))
    err=float(np.max(abs(split-a_dot)/magnitude))
    curl_error=float(np.max(abs(curl_grad(G)-W))/max(1.,peak))
    nonlinear_error=float(np.max(abs(self_strain+align-(dot(sx,sx)-2*a*a))/(1+abs(self_strain)+abs(align))))
    if max(err,curl_error,nonlinear_error)>1e-9: raise ValueError(('ledger identity',err,curl_error,nonlinear_error))
    eig,vec=np.linalg.eigh(S)
    weights=np.einsum('nij,ni->nj',vec,xi)**2
    contributions=eig*weights
    if np.max(abs(contributions.sum(axis=1)-a)/(1+np.sum(abs(contributions),axis=1)))>1e-9: raise ValueError('eigen ledger')
    values=dict(stretch=a,**terms)
    # A sampled signed ledger over regions, not material trajectories.
    regions={}
    for theta in (.25,.5,.75,.9):
        ok=R>=theta*peak
        weighted=R[ok]**2; weighted/=weighted.sum()
        regions[str(theta)]=dict(count=int(ok.sum()),volume_fraction=float(ok.sum()/g.n**3),
            negative_stretch_fraction=float(np.mean(a[ok]<0)),
            negative_a_dot_fraction=float(np.mean(a_dot[ok]<0)),
            enstrophy_weighted={key:float(np.dot(x[ok],weighted)) for key,x in values.items()},
            mean_eigen_alignment=np.einsum('ni,n->i',weights[ok],weighted).tolist(),
            mean_eigen_contribution=np.einsum('ni,n->i',contributions[ok],weighted).tolist())
    out=dict(omega_peak=peak,peak_grid=peak_grid,
             peak=dict(**{key:float(x[pidx]) for key,x in values.items()},
                       eigenvalues=eig[pidx].tolist(),alignment_squared=weights[pidx].tolist(),
                       eigen_contributions=contributions[pidx].tolist()),
             regions=regions,ledger_relative_error=err,curl_relative_error=curl_error,
             nonlinear_identity_relative_error=nonlinear_error,
             max_projection_gradient_residual=float(np.max(abs(grad_res))),
             max_projection_vorticity_residual=float(np.max(abs(w_res))))
    return out

def selftest():
    g=Grid(24,'f64',1)
    x,y,z=np.meshgrid(*[2*np.pi*np.arange(24)/24]*3,indexing='ij')
    for u in (np.array([np.sin(y),0*y,0*y]),np.array([np.sin(z),np.cos(z),0*z])):
        a=audit(g,g.project(g.F(u)),.01)
        assert abs(a['peak']['stretch'])<1e-10
        assert abs(a['peak']['projected_material_a_dot'])<1e-10
        assert a['max_projection_gradient_residual']<1e-10
    # Fully resolved low-mode Taylor-Green at t=0: pressure sign and projection.
    u=np.array([np.sin(x)*np.cos(y)*np.cos(z),-np.cos(x)*np.sin(y)*np.cos(z),0*z])
    a=audit(g,g.project(g.F(u)),.01)
    assert a['max_projection_gradient_residual']<1e-9,a['max_projection_gradient_residual']
    assert a['max_projection_vorticity_residual']<1e-9
    print('REVERSAL01_SELFTEST_PASS',flush=True)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--snapshot',type=Path);p.add_argument('--out',type=Path)
    p.add_argument('--workers',type=int,default=2);p.add_argument('--selftest',action='store_true')
    a=p.parse_args()
    selftest()
    if a.selftest:return
    trace=json.loads((a.snapshot/'trace.json').read_text())
    with np.load(a.snapshot/'checkpoint.npz',allow_pickle=False) as f:
        n=int(f['n']);t=float(f['t']);nu=float(f['nu']);v=f['v']
    with np.load(a.snapshot/'initial.npz',allow_pickle=False) as f: ih=fingerprint(f['v'])
    if ih!=trace['initial_sha256'] or n!=trace['n'] or t!=trace['t'] or nu!=trace['nu']:
        raise ValueError('metadata mismatch')
    if trace.get('field_sha256') and fingerprint(v)!=trace['field_sha256']:
        raise ValueError('checkpoint checksum mismatch')
    g=Grid(n,'f64',a.workers)
    if v.shape!=(3,*g.k2.shape) or not np.isfinite(v).all() or np.any(v[:,~g.mask]):
        raise ValueError('invalid Fourier field')
    v=v.astype(g.comp,copy=False)
    power=g.amp(v);E=g.sum(power)/2;Z=g.sum(g.k2*power)/2;del power
    if not np.allclose([E,2*Z],[trace['rows'][-1]['E'],trace['rows'][-1]['G']],rtol=3e-5,atol=1e-12):
        raise ValueError('checkpoint E/G mismatch')
    result=dict(scope='ARCHIVED_SNAPSHOT_ONLY',n=n,t=t,nu=nu,E=E,Z=Z,
                initial_sha256=ih,tail_max=max(q['tailG_near_cut'] for q in trace['rows']),
                regularity_R3='OPEN',universal_bound='UNKNOWN',
                note='Pressure is retained-mode pressure. Residual explicitly includes projection effects. Local instantaneous derivative, not causal history of a material vortex. No DNS evolution.',
                **audit(g,v,nu))
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(result,indent=2,allow_nan=False))
    print('REVERSAL01_RESULT '+json.dumps(result,allow_nan=False),flush=True)

if __name__=='__main__': main()
