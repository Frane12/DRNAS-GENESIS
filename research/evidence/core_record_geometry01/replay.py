"""Measure geometry on the exact same time steps as the RETURN-END01 trajectories."""
import argparse
import hashlib
import math
from pathlib import Path
import sys
import numpy as np

def strain(U,K,ir):
    n=U.shape[1]
    result=np.empty((n,n,n,3,3))
    for j in range(3):
        result[..., :,j]=np.moveaxis(ir(1j*K[j]*U),0,-1)
    return (result+np.swapaxes(result,-1,-2))*.5

def measure(U,K,q,ir,V,row,m,z0):
    # The solver works on the reduced period. Restore the physical units at output.
    omega_hat=np.stack([1j*(K[(i+1)%3]*U[(i+2)%3]-K[(i+2)%3]*U[(i+1)%3]) for i in range(3)])
    omega=np.moveaxis(ir(omega_hat),0,-1)
    n=U.shape[1]
    vol=V/n**3
    grad=strain(U,K,ir)
    work=float(np.einsum('...i,...ij,...j->',omega,grad,omega,optimize=True))*vol
    det_work=-4*float(np.sum(np.linalg.det(grad)))*vol
    z,qphys=row["Z"],row["Q"]
    zred=z/(m*m)
    cutoff=2*(zred/z0)**(1/3)*(1+max(0.,math.log(zred/z0)))**(2/3)
    best=0.
    retained=grad
    chosen=0
    k=4
    while k<=cutoff:
        band=strain(U*(m*m*q<=k*k),K,ir)
        w=min(1.,math.log2(cutoff/k))
        subtotal=w*vol*float(np.einsum('...i,...ij,...j->',omega,band,omega,optimize=True))
        if subtotal>best:
            chosen=k;best=subtotal;retained=grad-w*band
        k*=2
    eps_scale=max(1.,abs(row["W"]),.02*qphys)
    assert max(abs(m**3*work-row["W"]),abs(m**3*det_work-row["W"]),
               abs(m**3*best-row["M_soft"]))<1e-8*eps_scale

    cov=omega.reshape(-1,3).T@omega.reshape(-1,3)*vol
    ce,cv=np.linalg.eigh(cov)
    axis=cv[:,-1]
    delta=(ce[0]+ce[1])/ce.sum()
    local_eig, frame=np.linalg.eigh(retained)
    projections=np.einsum('...ij,...i->...j',frame,omega)
    w2=projections**2
    local_work=local_eig*w2
    # Equal-share reporting on degenerate eigenspaces preserves their work and weight.
    tol=1e-11*np.maximum(np.max(abs(local_eig),axis=-1),1.)
    lo=abs(local_eig[...,1]-local_eig[...,0])<tol
    hi=abs(local_eig[...,2]-local_eig[...,1])<tol
    for arr in (local_work,w2):
        for band,select in [(slice(None),lo&hi),(slice(0,2),lo&~hi),(slice(1,3),hi&~lo)]:
            if select.any():
                part=arr[select]
                part[:,band]=part[:,band].mean(axis=1,keepdims=True)
                arr[select]=part
    terms=local_work.sum(axis=(0,1,2))*vol*m**3
    maxwork=float(np.sum(local_eig[...,2]*np.sum(omega**2,axis=-1)))*vol*m**3
    fractions=w2.sum(axis=(0,1,2))*vol/(2*zred)
    net=row["W"]-row["M_soft"]
    assert abs(sum(terms)-net)<1e-8*eps_scale and abs(sum(fractions)-1)<1e-8
    # Independent bound for the e,e component of the residual strain.
    tee=np.einsum('i,...ij,j->...',axis,retained,axis,optimize=True)
    along=omega@axis
    local_ax=along**2*tee
    rms_tee=math.sqrt(np.sum(tee*tee)*vol/(2*zred))
    assert rms_tee<=.5*math.sqrt(max(0.,delta))+2e-8
    assert maxwork>=net-1e-8*eps_scale
    return dict(delta=float(delta),global_parallel=1-float(delta), chosen_cut=chosen,
                tee_relative=rms_tee, axial_term=float(np.sum(local_ax))*vol*m**3,
                cap_work=maxwork, alignment_loss=maxwork-net,
                **{f'axis_{j+1}':float(terms[j]) for j in range(3)},
                **{f'loc_weight_{j+1}':float(fractions[j]) for j in range(3)})

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('driver',type=Path);p.add_argument('source',type=Path);p.add_argument('out',type=Path)
    p.add_argument('--grid',type=int,required=True);p.add_argument('--step-factor',type=float,default=2.)
    p.add_argument('--shear',action='store_true')
    a=p.parse_args()
    source=a.driver.read_text()
    assert hashlib.sha256(source.encode()).hexdigest()=="14d7ca3156144492241f60749d0ecf71cfc2c2a04191330c49ae7c73ef7a8dbc"
    changes={"            row=observe(NL)":"            row=observe(NL)\n            row.update(measure(U,K,q,ir,V,row,m,z0))",
             'if row["Z_over_gate"]<.90 or (a.shear and time/m>=.5-1e-10):':'if time/m>=(.02 if a.shear else .60)-1e-10:'}
    for prev,new in changes.items():
        assert source.count(prev)==1
        source=source.replace(prev,new)
    sys.argv=[str(a.driver),str(a.source),str(a.out),"--grid",str(a.grid),"--step-factor",str(a.step_factor)]+(["--shear"] if a.shear else [])
    exec(compile(source,str(a.driver),'exec'),{'measure':measure,'__name__':'__main__'})
