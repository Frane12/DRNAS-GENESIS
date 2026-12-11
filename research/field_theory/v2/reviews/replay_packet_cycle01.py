"""Replay the archived paired covariance response; requires PACKET-CYCLE04 extracted JSONs.
Usage: python replay_packet_cycle01.py /path/to/packet_cycle04
Only interpret spatially and temporally resolved runs; this is not a DNS.
"""
import json, hashlib, sys
from pathlib import Path
import numpy as np
from scipy.integrate import trapezoid

def dot(a,b):
    return np.sum(a*b,axis=(-1,-2))

def replay(p):
    data=json.loads(p.read_text())
    if len(data["runs"])!=2:
        return None
    a,b=sorted(data["runs"],key=lambda x:-x["eps"])
    eps=a["eps"]
    n=min(len(a["rows"]),len(b["rows"]))
    a,b=a["rows"][:n],b["rows"][:n]
    t=np.array([r["t"] for r in a])
    assert np.allclose(t,[r["t"] for r in b])
    scale=np.sqrt(dot(np.array(a[0]["G"]),np.array(a[0]["G"])))
    def diff(key):
        return (np.array([r[key] for r in a])-np.array([r[key] for r in b]))/(2*eps)/scale[None,:,None,None]
    X,Y,Z=[diff(k) for k in ("G","Gdot","Gddot")]
    terms={k:diff(k) for k in ("P","L","R","V")}
    terms["V"]*=2
    R=np.sqrt(dot(X,X))
    rp=np.divide(dot(X,Y),R,out=np.zeros_like(R),where=R>1e-12)
    parts={k:np.divide(dot(X,v),R,out=np.zeros_like(R),where=R>1e-12) for k,v in terms.items()}
    parts["direction"]=np.divide(dot(Y,Y)-rp**2,R,out=np.zeros_like(R),where=R>1e-12)
    valid=np.all(np.isfinite(sum(parts.values())),axis=1)&(np.array([x["E"] for x in a])<1.1*a[0]["E"])&(np.array([x["E"] for x in b])<1.1*b[0]["E"])
    out=dict(file=p.name,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),nu=data["nu"],t=t.tolist(),R=R.tolist(),Rdot=rp.tolist(),parts={k:v.tolist() for k,v in parts.items()},valid=valid.tolist(),max_tensor_defect=float(np.max(abs(Z-sum(terms.values())))))
    for lo,hi in ((.8,1.2),(1.2,1.6),(.96,1.24)):
        m=(t>=lo-1e-8)&(t<=hi+1e-8)&valid
        if m.sum()<2 or t[m][-1]<hi-1e-8:
            continue
        ints={k:float(trapezoid(v[m,3],t[m])) for k,v in parts.items()}
        delta=float(rp[m,3][-1]-rp[m,3][0])
        out[f"D_{lo}_{hi}"]=dict(integrals=ints,delta_Rdot=delta,closure=sum(ints.values())-delta)
    return out

if __name__=="__main__":
    root=Path(sys.argv[1])
    out=[v for p in sorted(root.glob("cycle*json")) if (v:=replay(p)) is not None]
    print(json.dumps(out,indent=2))
