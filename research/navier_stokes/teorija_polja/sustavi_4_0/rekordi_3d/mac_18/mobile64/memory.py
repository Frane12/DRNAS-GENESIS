"""What makes up the three-snapshot action on the first two record hits?
Read only the DRNAS MAC18 ZIP. Run without -O. Fields are Fourier transformed
on the full complex cube; each conjugate pair is counted exactly once as a pair.
"""
import csv
import hashlib
import io
import json
from pathlib import Path
import sys
import zipfile

import numpy as np


def terms(p, q):
    """Amplitude, polarization and complex phase in one mode."""
    a = np.linalg.norm(p, axis=0)
    b = np.linalg.norm(q, axis=0)
    c = (p.conj() * q).sum(axis=0)
    return np.array([(a-b)**2, 2*(a*b-abs(c)), 2*(abs(c)-c.real)])


def probe(path):
    with zipfile.ZipFile(path) as a:
        def rows(table):
            return list(csv.DictReader(io.TextIOWrapper(a.open("lab/"+table+".csv"))))

        cfg = dict(s.split("=", 1) for s in a.read("lab/transit.txt").decode().splitlines() if "=" in s)
        assert cfg["format"] == "MAC18" and cfg["fields_included"] == "true"
        nu = float(cfg["nu_fp32"])
        records = [r for r in rows("record_fields") if r["role"] in ("initial","hit")][:3]
        assert [int(r["level"]) for r in records] == [0,1,2]
        n = json.loads(a.read("state.json"))["N"]
        assert 16 < n <= 160  # Nyquist must lie outside the counted ball.
        def read(row):
            raw = a.read("lab/"+row["file"])
            assert hashlib.sha256(raw).hexdigest() == row["sha256"]
            u = np.frombuffer(raw,"<f4").reshape((4,n,n,n))[:3]
            return np.fft.fftn(u.astype(float),axes=(-3,-2,-1),norm="forward")
        A, X, B = map(read, records)
        d, h = np.diff([float(r["t"]) for r in records])
        assert min(d,h) > 0
        joint = rows("joint")[:3]
        feed = rows("feedback")[:int(records[-1]["k"])+1]
        action = np.trapezoid([float(r["R2"]) for r in feed],[float(r["t"]) for r in feed])
        np.testing.assert_allclose(action,float(joint[0]["A_R"]),atol=1e-10)
    k = np.rint(n*np.fft.fftfreq(n))
    z,y,x = np.meshgrid(k,k,k,indexing="ij",sparse=True)
    square = x*x+y*y+z*z
    r = nu*sum((n/np.pi*np.sin(np.pi*j/n))**2 for j in (x,y,z))
    def ratio(a,b,zero):
        return np.divide(a,b,out=np.full_like(r,zero),where=r>0)
    def den(T):
        return -np.expm1(-2*r*T)
    alpha = np.exp(-r*d)*ratio(den(h),den(d+h),h/(d+h))
    beta = np.exp(-r*h)*ratio(den(d),den(d+h),d/(d+h))
    weight = ratio(r,np.tanh(r*d),1/d)+ratio(r,np.tanh(r*h),1/h)
    def C(a,b,T):
        return ratio(2*r,den(T),1/T)*np.sum(abs(a-np.exp(-r*T)*b)**2,axis=0)

    # Independent reference, direct excess of two heat costs over one.
    diff = C(A,X,d)+C(X,B,h)-C(A,B,d+h)
    p,q = X-alpha*A, beta*B
    parts = weight*terms(p,q)
    total = weight*np.sum(abs(p-q)**2,axis=0)
    np.testing.assert_allclose(diff,total,atol=2e-14,rtol=1e-11)
    np.testing.assert_allclose(parts.sum(axis=0),total,atol=2e-14,rtol=1e-11)
    assert np.min(parts)>-1e-14
    # Lower bound given the three norms alone (triangle inequality).
    lengths = np.array([np.linalg.norm(X,axis=0),alpha*np.linalg.norm(A,axis=0),
                        beta*np.linalg.norm(B,axis=0)])
    lower = weight*np.maximum(2*lengths.max(axis=0)-lengths.sum(axis=0),0)**2
    assert (lower <= parts[0]+1e-14).all()
    # Coarsen the observed modal powers to three norms per entire band.
    # This loses all information on redistribution within the band.
    def report(mask):
        vec = (np.sqrt(weight[mask])*lengths[:,mask])
        lens = np.linalg.norm(vec,axis=1)
        pooled = max(0.,2*lens.max()-lens.sum())**2
        a,b,c = parts[:,mask].sum(axis=1)
        s = total[mask].sum()
        floor = lower[mask].sum()
        assert pooled <= floor+1e-13
        return dict(J=s,rho=s/action,amplitude=a,polarization=b,phase=c,
                    modal_floor=floor,pooled_floor=pooled,
                    modal_floor_fraction=floor/s if s>1e-16 else None)
    M = (square>1)&(square<=64)
    bands = {f"{lo}_{hi}":report((square>lo**2)&(square<=hi**2))
             for lo,hi in [(1,8),(2,8),(4,8),(1,2),(2,4),(8,16)]}
    for lo,row in zip((1,2,4),joint):
        assert int(row["M_lo_exclusive"])==lo
        np.testing.assert_allclose(bands[f"{lo}_8"]["J"],float(row["J_M"]),atol=3e-7)
    by_pair=[]
    for iz,iy,ix in np.argwhere(M):
        mode = tuple(int(k[i]) for i in (ix,iy,iz))
        if next(v for v in mode if v)<0:
            continue
        a,b,c = 2*parts[:,iz,iy,ix]
        value = 2*total[iz,iy,ix]
        by_pair.append(dict(k=mode,J=value,amplitude=a,polarization=b,phase=c,
                            fraction=value/bands["1_8"]["J"]))
    np.testing.assert_allclose(sum(r["J"] for r in by_pair),bands["1_8"]["J"],atol=1e-13)
    by_pair.sort(key=lambda r:r["J"],reverse=True)
    monitored = next(row for row in by_pair if row["k"]==(1,2,0))
    return dict(file=Path(path).name,N=n,A_R=action,bands=bands,monitored=monitored,
                top=by_pair[:10],max_mode_cost_defect=np.max(abs(diff-total)),
                max_mode_split_defect=np.max(abs(total-parts.sum(axis=0))))


def self_test():
    # Same magnitudes. Reversing sign changes the phase term, whereas rotating
    # into the other transverse direction changes the polarization term.
    p=np.array([1.,0.],dtype=complex)
    for q,expected in [(p,[0,0,0]),(-p,[0,0,4]),(1j*p,[0,0,2]),
                       (p[::-1],[0,2,0]),(2*p,[1,0,0])]:
        np.testing.assert_allclose(terms(p,q),expected,atol=1e-14)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    self_test()
    print(json.dumps([probe(p) for p in sys.argv[1:]],indent=2,allow_nan=False))

