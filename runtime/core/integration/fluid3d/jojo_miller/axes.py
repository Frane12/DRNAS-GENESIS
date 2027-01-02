"""Block calculus for the two different envelopes. All arrays are real symmetric."""
import numpy as np
from scipy.linalg import eigh


def block(values,rtol):
    scale=max(np.max(abs(values)),np.finfo(float).tiny)
    return values[-1]-values<=rtol*scale


def angles(V,W,gaps,drivers,G):
    # External rotation of a cluster. No gap inside the cluster is divided out.
    coupling=np.array([W.T@D@V for D in drivers])
    coeff=coupling/gaps[:,None] if gaps.size else coupling
    # Euclidean projector speed, independent of any internal basis spin.
    Q,R=np.linalg.qr(V)
    Y=(np.eye(3)-Q@Q.T)@W@coeff@np.linalg.inv(R)
    gram=np.einsum('aij,bij->ab',Y,Y)
    speed2=np.sum(Y.sum(0)**2)
    return dict(projector=Q@Q.T,speed2=speed2,gram=gram,cross=gram.sum()-gram.trace(),
                metric_speed2=np.sum(coeff.sum(0)**2),drivers=Y,
                condition=np.linalg.cond(G))


def envelope(G,B,H,forces,rtol=1.e-8):
    # G is PSD. Singular cases supply only a diagnostic on its current support.
    g,X=eigh(G)
    support=g>max(g[-1],0)*rtol
    if not support.any():
        return dict(status='REFINE',rank=0,reason='empty metric')
    S=X[:,support]/np.sqrt(g[support])
    rate,Y=eigh(S.T@B@S)
    U=S@Y
    top=block(rate,rtol)
    V,W=U[:,top],U[:,~top]
    lam=rate[-1]
    J=H-B@S@S.T@B
    slopes=np.linalg.eigvalsh(V.T@J@V)
    demand=V.T@B@S@S.T@B@V
    gaps=rate[top][None,:]-rate[~top][:,None]
    # Each column uses its own rate for near coincidences.
    D=np.array([W.T@(h@V-(b@V)*rate[top]) for b,h in forces])
    coeff=D/gaps if gaps.size else D
    Q,R=np.linalg.qr(V)
    Y=(np.eye(3)-Q@Q.T)@W@coeff@np.linalg.inv(R)
    gram=np.einsum('aij,bij->ab',Y,Y)
    motion=dict(projector=Q@Q.T,speed2=float(np.sum(Y.sum(0)**2)),gram=gram,
                cross=gram.sum()-gram.trace(),drivers=Y,metric_speed2=np.sum(coeff.sum(0)**2))
    # Leading ordinary G eigenspace: first split by B on this block, then H_eff.
    leading=block(g,rtol)
    L,N=X[:,leading],X[:,~leading]
    b,T=eigh(L.T@B@L)
    active=L@T[:,block(b,rtol)]
    denom=g[-1]-g[~leading]
    Z=N.T@B@active
    bonus=2*Z.T@(Z/denom[:,None])
    fixed=active.T@H@active
    threshold=(b[-1]**2/g[-1])*np.eye(active.shape[1])-fixed
    opening=np.linalg.eigvalsh(bonus-threshold)
    principal=dict(projector=L@L.T,block=int(leading.sum()),right_projector=active@active.T,
                   value=g[-1],slope=b[-1],fixed=fixed,rotation=bonus,
                   threshold=threshold,log_acceleration=opening/g[-1],
                   curvature=np.linalg.eigvalsh(fixed+bonus),
                   motion=angles(L,N,denom,forces[:,0],np.eye(3)))
    rank=int(support.sum())
    return dict(status='PASS' if rank==3 else 'REFINE',rank=rank,condition=g[-1]/g[support][0],
                J=J,relative=lam,rates=rate,block=int(top.sum()),basis=V,
                slope_block=slopes,required=demand,available=V.T@H@V,
                motion=motion,principal=principal,
                cluster_tol=rtol,smallest_gap=float(gaps.min()) if gaps.size else None)


def rotation_gate(g,b,axis,channels):
    """Minimum multiplier of the signed orientation part which opens any ray."""
    out=[]
    for i,a in enumerate(axis):
        if a['rank']<3:
            out.append(dict(status='REFINE'))
            continue
        v=a['basis']
        term={name:t[i] for name,t in channels.items()}
        T=term['turn']
        A=b[i]-T
        rates=eigh(A,g[i],eigvals_only=True)
        scale=max(np.linalg.norm(a['rates']),np.linalg.norm(rates),np.finfo(float).tiny)
        threshold=None
        if rates[-1]<-1e-8*scale:
            eig=eigh(T,-A,eigvals_only=True)
            if eig[-1]>0:
                threshold=1./eig[-1]
            status='REQUIRED' if threshold is not None else 'CLOSED'
        else:
            status='ALREADY_OPEN' if rates[-1]>1e-8*scale else 'REFINE'
        reduced=term['stretch']+term['visc']
        out.append(dict(status=status,threshold=threshold,without_turn=rates,
                        without_residuals=eigh(reduced,g[i],eigvals_only=True),
                        restricted={k:v.T@t@v for k,t in term.items()}))
    return out


def oblique(G,B,tol=1e-8):
    """Split by distinct eigenspaces of G, including every tied direction."""
    g,X=eigh(G)
    blocks=[]
    D=np.zeros_like(G)
    start=0
    for end in range(1,4):
        if end==3 or g[end]-g[start]>tol*max(abs(g)):
            L=X[:,start:end]
            part=L.T@B@L
            blocks.append(dict(projector=L@L.T,slopes=np.linalg.eigvalsh(part)))
            D+=L@part@L.T
            start=end
    m=np.linalg.eigvalsh(D)[-1]
    eps=tol*np.linalg.norm(B)
    rho=eigh(B-D,-D,eigvals_only=True)[-1] if m < -eps else None
    return dict(blocks=blocks,diagonal=D,rho=rho,
                status='TESTED' if rho is not None else 'OPEN_BLOCK' if m>eps else 'REFINE')
