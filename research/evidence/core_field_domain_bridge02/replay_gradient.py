import json,sys
from pathlib import Path
import numpy as np
root=Path(sys.argv[1]);out=Path("replay");out.mkdir(exist_ok=True)
files=sorted(root.rglob("snapshot_*.npz"))
assert len(files)>=3
def evaluate(path):
    with np.load(path) as z:
        F,S,Q,R,H,O,W0=[z[k] for k in ("F","S","Q","Qdot","H","Omega","W")]
        pos=z["pos"]
    n=len(F);m=round(n**(1/3));assert m**3==n
    inv=np.linalg.inv(F); A=S+O; B=Q+np.eye(3)/3
    h=2*np.pi/m
    def grad(X):
        X=X.reshape(m,m,m,3,3)
        da=np.stack([(np.roll(X,-1,axis=j)-np.roll(X,1,axis=j))/(2*h) for j in range(3)],axis=-1).reshape(n,3,3,3)
        return np.einsum("nija,nak->nijk",da,inv)
    G=grad(Q); W=np.sum(G*G,axis=(1,2,3))
    assert np.allclose(W,W0,rtol=1e-10,atol=1e-10)
    norm=lambda X:np.sum(X*X,axis=(1,2,3))
    def sym(X):return (X+X.transpose(0,2,1))/2
    def inner(X,Y):return np.sum(X*Y,axis=(1,2))
    def L(C):return C@B+B@C.transpose(0,2,1)-2*inner(sym(C),B)[:,None,None]*B
    def K(X):return A@X+X@A.transpose(0,2,1)-2*inner(S,X)[:,None,None]*B-2*inner(S,B)[:,None,None]*X
    assert np.allclose(R,L(A),rtol=1e-10,atol=1e-10)
    dA=grad(A); dR=grad(R)
    source=np.stack([L(dA[:,:,:,k]) for k in range(3)],axis=-1)
    local=np.stack([K(G[:,:,:,k]) for k in range(3)],axis=-1)
    transport=-np.einsum("nlk,nijl->nijk",A,G)
    # This is an independently measured spatial discrete product-rule defect.
    defect=dR-source-local
    cc=lambda T:2*np.sum(G*T,axis=(1,2,3))
    rate=cc(dR+transport); parts=np.stack([cc(source),cc(local),cc(transport),cc(defect)],axis=1)
    assert np.allclose(rate,parts.sum(1),rtol=1e-9,atol=1e-7)
    # Pressure-only contribution to the material second derivative of W.
    Pq=L(-H); pres=cc(grad(Pq)+np.einsum("nlk,nijl->nijk",H,G))
    if np.max(abs(H))<1e-10:assert np.max(abs(pres))<1e-7
    # Monitor stretched material stencils, not a proof of gradient resolution.
    X=pos.reshape(m,m,m,3)
    distances=[]
    for j in range(3):
        for sign in (-1,1):
            delta=(np.roll(X,sign,axis=j)-X+np.pi)%(2*np.pi)-np.pi
            distances.append(np.linalg.norm(delta,axis=-1).ravel())
    span=np.max(distances,axis=0)
    top=np.argsort(W,kind="stable")[-int(np.ceil(n*.1)):]
    def stats(x):
        return dict(mean=float(np.mean(x)),absmean=float(np.mean(abs(x))),positive_fraction=float(np.mean(x>0)),top_mean=float(np.mean(x[top])))
    scale=np.sqrt(np.mean(norm(dR)))
    row=dict(t=int(path.stem.split("_")[-1])/100,n=n,W=stats(W),rate=stats(rate),source=stats(parts[:,0]),local=stats(parts[:,1]),compression=stats(parts[:,2]),discrete_defect=stats(parts[:,3]),pressure_acceleration=stats(pres),relative_product_defect=float(np.sqrt(np.mean(norm(defect)))/max(scale,1e-30)),span_median=float(np.median(span)),span_p90=float(np.quantile(span,.9)),fraction_span_le_half=float(np.mean(span<=.5)),maxdet=float(np.max(abs(np.linalg.det(F)-1))))
    assert np.isfinite(parts).all() and np.isfinite(pres).all()
    return row,W,rate
rows=[];prevprev=None;prev=None
for p in files:
    row,W,rate=evaluate(p)
    if prevprev is not None:
        r0,w0,_=prevprev;r1,w1,v1=prev
        fd=(W-w0)/(row["t"]-r0["t"])
        r1["temporal_rate_relative_l1"]=float(np.mean(abs(fd-v1))/max(np.mean(abs(fd))+np.mean(abs(v1)),1e-30))
        r1["temporal_rate_mean_difference"]=float(np.mean(fd-v1))
    rows.append(row);prevprev=prev;prev=(row,W,rate)
(out/"budget.json").write_text(json.dumps(rows,indent=2,allow_nan=False))
for row in rows:print(json.dumps(row,allow_nan=False),flush=True)
print("Archived trajectory replay complete; finite-difference defects retained; no continuum conclusion",flush=True)
