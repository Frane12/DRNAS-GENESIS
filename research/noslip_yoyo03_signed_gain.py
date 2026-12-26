"""Body-fitted no-slip 3D NS with Taylor-Hood FEM and advected marker.
No forcing or Brinkman penalty. Linear tetrahedra approximate curved walls.
Midpoint velocity/marker, skew convection, weak divergence constraint.
"""
import argparse,json
import numpy as np
import gmsh
from skfem import MeshTet,Basis,ElementTetP1,ElementTetP2,ElementVector,BilinearForm,LinearForm,asm
from skfem.helpers import dot,ddot,grad,div
from scipy.sparse import bmat
from scipy.sparse.linalg import splu,spsolve

@BilinearForm
def mass(u,v,w): return dot(u,v)
@BilinearForm
def stiff(u,v,w): return ddot(grad(u),grad(v))
@BilinearForm
def divergence(u,q,w): return div(u)*q
@BilinearForm
def scalar_mass(u,v,w): return u*v
@LinearForm
def convection(v,w):
    a=w.vel
    adv_a=np.einsum('ij...,j...->i...',a.grad,a)
    adv_v=np.einsum('ij...,j...->i...',grad(v),a)
    return .5*(dot(adv_a,v)-dot(adv_v,a))
@BilinearForm
def marker_adv(q,v,w):
    return .5*(dot(w.vel,grad(q))*v-dot(w.vel,grad(v))*q)

def mesh_for(geometry,h):
    R=1.5; r=.75; volume=2*np.pi**2*R*r*r
    gmsh.initialize()
    try:
        gmsh.option.setNumber('General.Terminal',0)
        gmsh.option.setNumber('General.NumThreads',1)
        gmsh.model.add(geometry)
        if geometry=='torus':
            gmsh.model.occ.addTorus(0,0,0,R,r)
        else:
            gmsh.model.occ.addSphere(R,0,0,(3*volume/(4*np.pi))**(1/3))
        gmsh.model.occ.synchronize()
        gmsh.option.setNumber('Mesh.MeshSizeMin',h)
        gmsh.option.setNumber('Mesh.MeshSizeMax',h)
        gmsh.model.mesh.generate(3)
        tags,xyz,_=gmsh.model.mesh.getNodes()
        _,conn=gmsh.model.mesh.getElementsByType(4)
        ix=np.argsort(tags); t=ix[np.searchsorted(tags[ix],conn)]
        used,inv=np.unique(t,return_inverse=True)
        return MeshTet(xyz.reshape(-1,3)[used].T,inv.reshape(-1,4).T),volume
    finally:
        gmsh.finalize()

def run(geometry,h,A,nu,T,dt,sign):
    mesh,Vtarget=mesh_for(geometry,h)
    U=Basis(mesh,ElementVector(ElementTetP2()),intorder=6)
    S=Basis(mesh,ElementTetP1(),intorder=6)
    M=asm(mass,U).tocsc(); K=asm(stiff,U).tocsc()
    B=asm(divergence,U,S).tocsc(); H=asm(scalar_mass,S).tocsc()
    wall=U.get_dofs().all()
    free=np.setdiff1d(np.arange(U.N+S.N),np.r_[wall,U.N])
    def factor(mat):
        return splu(bmat([[mat,-B.T],[B,None]],format='csc')[free,:][:,free].tocsc())
    def solve(lu,f):
        z=np.zeros(U.N+S.N); z[free]=lu.solve(np.r_[f,np.zeros(S.N)][free])
        return z[:U.N],z[U.N:]
    def initial(x):
        d=x-np.array([1.5,0,0]).reshape(3,*([1]*(x.ndim-1)))
        b=.67; q=np.maximum(1-np.sum(d*d,axis=0)/b**2,0)
        g=1+.25*d[0]/b+.15*d[2]/b
        dg=np.array([.25,0,.15]).reshape(3,*([1]*(x.ndim-1)))/b
        df=-8*d/b**2*q**3*g+q**4*dg
        return np.array([df[1]-.3*df[2],.25*df[2]-df[0],.3*df[0]-.25*df[1]])
    @LinearForm
    def load(v,w): return dot(initial(w.x),v)
    u,_=solve(factor(M),asm(load,U))
    raw_norm=np.sqrt(u@(M@u))
    u*=sign*A*np.sqrt(Vtarget)/raw_norm
    masslu=factor(M)
    ul=u.copy()
    Au,_=solve(masslu,K@u)
    Bu,_=solve(masslu,asm(convection,U,vel=U.interpolate(u)))
    initial_curvature=-4*nu*float(Au@(M@Bu))/float(u@(M@u))
    def integ(x): return float(np.sum(x*U.dx))
    V=integ(np.ones_like(U.dx))
    E0=.5*float(u@(M@u))
    xyz=S.doflocs; d=xyz-np.array([[1.5],[0],[0]])
    chi=np.maximum(1-np.sum(d*d,axis=0)/.72**2,0)**3
    mass0=float(np.sum(H@chi)); l20=float(chi@(H@chi))
    def eb(u,c):
        f=U.interpolate(u); return integ(.5*dot(f,f)*S.interpolate(c))
    EB0=eb(u,chi)
    steps=int(round(T/dt)); dt=T/steps
    L=factor(M+dt*nu*K/2)
    Rmat=M-dt*nu*K/2
    def diag(u,ul):
        a,_=solve(masslu,K@u)
        b,_=solve(masslu,asm(convection,U,vel=U.interpolate(u)))
        al,_=solve(masslu,K@ul)
        q=float(u@(M@u)); ql=float(ul@(M@ul))
        lam=float(u@(K@u))/q; laml=float(ul@(K@ul))/ql
        return dict(Nlog=float(np.log(ql/q)),Lambda=lam,Lambda_linear=laml,
            nonlinear_source=-2*float(a@(M@b))/q,
            variance=float(a@(M@a))/q-lam**2,
            variance_linear=float(al@(M@al))/ql-laml**2)
    d0=diag(u,ul)
    samples=[[0.,d0]]
    trace=[]; gsum=0.; lsum=0.; pos=0.; neg=0.; max_nl=0.; max_balance=0.; max_local=0.
    max_wall=0.; max_div=0.; max_marker_mass=0.; max_marker_l2=0.
    Eprev=E0; EBprev=EB0; roots=[]; prev=None; Jprev=None; T90=None; T99=None
    for i in range(steps):
        old=u.copy(); trial=old.copy(); rhs0=Rmat@old
        for it in range(60):
            mid=(old+trial)/2
            new,pi=solve(L,rhs0-dt*asm(convection,U,vel=U.interpolate(mid)))
            err=np.linalg.norm(new-trial)/max(np.linalg.norm(new),1e-14)
            trial=new
            if err<1e-10: break
        else: raise RuntimeError(f'nonlinear midpoint failed step={i} err={err}')
        max_nl=max(max_nl,it+1); u=trial
        ul,_=solve(L,Rmat@ul)
        if i<10 or (i+1)%max(1,int(round(.05/dt)))==0 or i==steps-1:
            samples.append([(i+1)*dt,diag(u,ul)])
        um=(old+u)/2; v=U.interpolate(um); p=pi/dt
        p-=integ(S.interpolate(p))/V
        pf=S.interpolate(p)
        C=asm(marker_adv,S,vel=v).tocsc()
        chnew=spsolve(H+dt*C/2,(H-dt*C/2)@chi)
        cm=S.interpolate((chi+chnew)/2)
        e=.5*dot(v,v); ge=np.einsum('i...,ij...->j...',v,v.grad)
        g2=np.sum(v.grad**2,axis=(0,1))
        JP=integ(pf*dot(v,cm.grad)); JV=-nu*integ(dot(ge,cm.grad)); DB=nu*integ(cm*g2)
        J=JP+JV; D=nu*integ(g2)
        E=.5*float(u@(M@u)); EB=eb(u,chnew)
        gsum+=dt*D; lsum+=dt*(J-DB); pos+=dt*max(J,0); neg+=dt*min(J,0)
        t=(i+1)*dt; tm=t-dt/2
        if Jprev is not None and Jprev*J<0:
            roots.append([float(prev-Jprev*(tm-prev)/(J-Jprev)), 'influx' if J>0 else 'outflux'])
        prev=tm; Jprev=J
        if T90 is None and E<=.1*E0: T90=t-dt+dt*(Eprev-.1*E0)/(Eprev-E)
        if T99 is None and E<=.01*E0: T99=t-dt+dt*(Eprev-.01*E0)/(Eprev-E)
        max_balance=max(max_balance,abs(E-E0+gsum)/E0)
        max_local=max(max_local,abs(EB-EB0-lsum)/EB0)
        max_wall=max(max_wall,float(np.max(abs(u[wall]))))
        max_div=max(max_div,float(np.linalg.norm(B@u)))
        max_marker_mass=max(max_marker_mass,abs(float(np.sum(H@chnew))-mass0)/mass0)
        max_marker_l2=max(max_marker_l2,abs(float(chnew@(H@chnew))-l20)/l20)
        trace.append(dict(t=t,tm=tm,E=E,EB=EB,JP=JP,Jnu=JV,DB=DB,D=D,
            local_step_residual=(EB-EBprev)/dt-J+DB,global_step_residual=(E-Eprev)/dt+D,
            divergence_L2=np.sqrt(integ(div(v)**2)),marker_min=float(chnew.min()),marker_max=float(chnew.max())))
        Eprev=E; EBprev=EB; chi=chnew
    return dict(sign=sign,initial_curvature=initial_curvature,initial_nonlinear_source=d0['nonlinear_source'],
        early_curvature_estimate=2*samples[1][1]['Nlog']/dt**2,
        Nlog_min=min(x[1]['Nlog'] for x in samples),Nlog_max=max(x[1]['Nlog'] for x in samples),
        Nlog_final=samples[-1][1]['Nlog'],diagnostic_trace=samples,
        geometry=geometry,h=h,A=A,nu=nu,T=T,dt=dt,tetrahedra=mesh.t.shape[1],velocity_dofs=U.N,
        pressure_dofs=S.N,volume=V,target_volume=Vtarget,volume_relative_error=(V-Vtarget)/Vtarget,
        E0=E0,EB0=EB0,marker_mass0=mass0,flux_roots=roots,positive_flux=pos/EB0,negative_flux=neg/EB0,
        global_remaining=E/E0,material_remaining=EB/EB0,T90=T90,T99=T99,
        global_balance_error=max_balance,local_balance_error=max_local,max_nonlinear_iterations=max_nl,
        max_wall_dof=max_wall,max_weak_divergence=max_div,max_marker_mass_drift=max_marker_mass,
        max_marker_L2_drift=max_marker_l2,marker_min=min(x['marker_min'] for x in trace),
        marker_max=max(x['marker_max'] for x in trace),max_divergence_L2=max(x['divergence_L2'] for x in trace),trace=trace)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--geometry',choices=['sphere','torus'],required=True)
    for k,d in [('h',.45),('A',.15),('nu',.07),('T',4.),('dt',.02)]:p.add_argument('--'+k,type=float,default=d)
    p.add_argument('--out',default='result.json')
    p.add_argument('--sign',type=int,choices=[-1,1],default=1)
    a=p.parse_args(); r=run(a.geometry,a.h,a.A,a.nu,a.T,a.dt,a.sign)
    with open(a.out,'w') as f:json.dump(r,f,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else (_ for _ in ()).throw(TypeError(type(x).__name__)))
    print(json.dumps({k:v for k,v in r.items() if k not in ('trace','diagnostic_trace')},indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else (_ for _ in ()).throw(TypeError(type(x).__name__))))
