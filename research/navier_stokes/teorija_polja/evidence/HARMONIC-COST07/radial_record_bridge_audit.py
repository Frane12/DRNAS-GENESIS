"""Exact scalar radial multiplier checks and archived TG snapshots, T3 means only."""
from fractions import Fraction as F
import hashlib, io, json, zipfile, sys
from pathlib import Path
import numpy as np
import scipy.fft as ft
rho=F(1,16); x0=1+3*rho; c=(1-rho)*(1-x0/4); upper=1-rho

def w(x): return min(F(1),max(F(0),(x-1)/3))
def audit_exact():
    n=0
    for a in range(1,2001):
        x=F(a,4)
        z=w(x)-rho; R=rho*max(1-x,0)+(1-rho)*max(x-4,0)
        assert (x-x0)*z==3*z*z+R
        assert 0<=(x-x0)*z<=upper*x
        if x>=4: assert (x-x0)*z>=c*x
        n+=3
    return n

def audit_archive(p):
    p=Path(p); rows=[]
    with zipfile.ZipFile(p) as z:
        assert z.testzip() is None
        buf=z.read('fourier-checkpoints.npz')
    with np.load(io.BytesIO(buf)) as f:
        for name in f.files:
            u=f[name]; n=u.shape[1]; k=ft.fftfreq(n,1/n); k2=k[:,None,None]**2+k[None,:,None]**2+k[None,None,:]**2
            s=np.sum(abs(u)**2,axis=0); Y=float(np.sum(k2*s)); cs=[]
            for K in (8,16,32):
                x=k2/K**2; U=x>=.25; W=np.clip((x-1)/3,0,1); V=(W-float(rho))*U
                Z=float(.5*np.sum(V*s)); D=float(np.sum(k2*V*s)); Dc=float(np.sum((k2-float(x0)*K**2)*V*s)); Yh=float(np.sum(k2*s*(x>=4)))
                R=float(rho)*np.maximum(1-x,0)+float(1-rho)*np.maximum(x-4,0)
                direct=float(K**2*np.sum(U*s*(3*(W-float(rho))**2+R)))
                cs.append(dict(K=K,Z=Z,Y=Y,Yhi=Yh,Dcenter=Dc,ratio=Dc/Y if Y else 0.,high_fraction=Yh/Y if Y else 0.,decomposition_error=abs(Dc-direct),shift_error=abs(Dc-(D-2*float(x0)*K**2*Z)),lower_margin=Dc-float(c)*Yh,upper_margin=float(upper)*Y-Dc))
            rows.append(dict(name=name,n=n,cuts=cs))
    return dict(archive=p.name,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),npz_sha256=hashlib.sha256(buf).hexdigest(),rows=rows)

if __name__=='__main__':
    archives=[audit_archive(p) for p in sys.argv[1:]]
    panels=[q for a in archives for r in a['rows'] for q in r['cuts']]
    result=dict(exact_fraction_checks=audit_exact(),c_rho=str(c),upper=str(upper),panels=len(panels),max_shift_error=max(q['shift_error'] for q in panels),max_decomposition_error=max(q['decomposition_error'] for q in panels),min_lower_margin=min(q['lower_margin'] for q in panels),min_upper_margin=min(q['upper_margin'] for q in panels),archives=archives)
    Path(__file__).with_name('radial_record_bridge_results.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='archives'},indent=2))
    for a in archives:
        for r in a['rows']:
            print(r['n'],r['name'],[(q['K'],round(q['ratio'],9),round(q['high_fraction'],9),round(q['lower_margin'],9)) for q in r['cuts']])
