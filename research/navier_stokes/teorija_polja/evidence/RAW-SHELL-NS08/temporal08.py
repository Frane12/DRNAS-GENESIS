"""NS08: exact space-time projection checks and scalar replay of NS04 crossings.
No new DNS, and sampled quadrature is not a continuum certificate.
"""
import argparse, hashlib, json, zipfile
from fractions import Fraction as F
from random import Random
from pathlib import Path
import numpy as np

CASES = {
    '96-80': 'c82af73efb167832b2893abfdd2f2ee718f948d6afcce3f40b06cfc1f7adb2e8',
    '96-160': '53a13e088bc9789bc933197406a85a77731c9cd5423e9ea77ad99e65481eb6d8',
    '128-80': 'ab49754f2e9b3562e77dc4a85a0a170e4db8171653f07d16e454ef9d6a4058ff',
}

def exact():
    rng=Random(2026121408); checks=0
    dot=lambda a,b:sum(x*y for x,y in zip(a,b))
    for i in range(4000):
        rows=[]
        for k in range(5):
            v=[F(rng.randrange(-7,8),rng.randrange(1,8)) for _ in range(3)]
            f=[F(rng.randrange(-7,8),rng.randrange(1,8)) for _ in range(3)]
            if i%7==0 and k==0 or i%101==0:v=[F(0)]*3
            if i%13==0:f=[-2*x for x in v]
            if i%17==0:f=[2*x for x in v]
            h=F(rng.randrange(1,8),rng.randrange(1,8))
            d,s,j=dot(v,v),dot(f,f),2*dot(v,f)
            b=j*j/(4*d) if d else F(0)
            assert j*j<=4*d*s and (d or j==0); checks+=1
            assert s-b>=0;checks+=1
            assert s-dot([x-y for x,y in zip(v,f)],[x-y for x,y in zip(v,f)])==j-d;checks+=1
            rows.append((h,d,s,j,b))
        D,S,J,Q=[sum(r[0]*r[k] for r in rows) for k in (1,2,3,4)]
        base=J*J/(4*D) if D else F(0)
        avg=J/(2*D) if D else F(0)
        variance=sum(h*d*(j/(2*d)-avg)**2 for h,d,s,j,b in rows if d)
        perp=sum(h*(s-b) for h,d,s,j,b in rows)
        assert Q-base==variance;checks+=1
        assert S==base+variance+perp;checks+=1
        assert S>=Q>=base>=0;checks+=1
        L=F(rng.randrange(10),7);delta=J-D-L
        assert delta<=S-L;checks+=1
        if D:
            assert S>=(delta+D+L)**2/(4*D);checks+=1
        else:
            assert delta==-L;checks+=1
    return checks

def analyze(o):
    rows=o['rows']; t=np.array([r['t'] for r in rows]); p=np.array([r['P'] for r in rows]); c=o['summary']['crossing']
    assert c and c['start']<c['end'];knots=np.array([c['start']]+[x for x in t if c['start']<x<c['end']]+[c['end']])
    assert abs(np.interp(knots[0],t,p)-.1)<1e-10 and abs(np.interp(knots[-1],t,p)-.2)<1e-10
    def series(key):return np.interp(knots,t,[r[key] for r in rows])
    def integ(x):return float(np.trapezoid(x,knots))
    d=series('gap');l=series('damping');j=series('high_signed')+series('diss');e=series('remote')
    assert d.min()>0 and l.min()>=-1e-12
    D,L,J,E=map(integ,(d,l,j,e));delta=J-D-L
    assert abs(D+L-c['viscous'])<1e-10 and abs(delta-c['high_signed'])<1e-10
    base=J*J/(4*D); Q=integ(j*j/(4*d)); variance=integ(d*(j/(2*d)-J/(2*D))**2)
    coarse=J*J/(4*(D+L));assert Q>=base-1e-12 and base>=coarse-1e-12 and abs(Q-base-variance)<1e-11
    return dict(n=o['n'],dt=o['dt'],knots=len(knots),start=float(knots[0]),end=float(knots[-1]),D=D,L=L,J=J,remote=E,
        delta=delta,balance_defect=abs(delta+E-.1),coarse_floor=coarse,global_floor=base,pointwise_floor=Q,time_variance=variance,
        variance_defect=abs(Q-base-variance),min_active_gap=float(d.min()),max_active_gap=float(d.max()),max_local_floor=float((j*j/(4*d)).max()),
        scope='trapezoid with linearly interpolated scalar knots; lower bounds for compatible sampled force, not measured force or certified PDE integral')

def main():
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path);p.add_argument('--out',type=Path);a=p.parse_args()
    count=exact(); print('NS08_EXACT',count,flush=True)
    if a.root:
        data=[]
        for tag,digest in CASES.items():
            path=a.root/('stress-'+tag+'.zip')
            with path.open('rb') as f:actual=hashlib.file_digest(f,'sha256').hexdigest()
            assert actual==digest,(tag,actual,digest)
            with zipfile.ZipFile(path) as z:
                assert z.testzip() is None
                names=[n for n in z.namelist() if n.endswith('stress04.json')];assert len(names)==1
                row=analyze(json.loads(z.read(names[0])))
            data.append(row);print('NS08_ROW',json.dumps(row,allow_nan=False),flush=True)
        out=dict(exact_checks=count,rows=data,global_R3='OPEN',scope='archived scalars only; no new DNS')
        a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
        print('NS08_FINAL',json.dumps(out,allow_nan=False),flush=True)
if __name__=='__main__':main()
