"""Archive-only test of high-tail energy reserve and signed production. T3 integrals, not R3 certificate."""
import io, json, zipfile, hashlib, sys
from pathlib import Path
from fractions import Fraction as F
import random
import numpy as np
import scipy.fft as ft

NU=.015
VOL=(2*np.pi)**3

def algebra():
    rng=random.Random(20261216); count=0
    # x=t^4, R=r^4; maximizing x^(3/4)-x with x>=R reduces to t^3-t^4.
    for _ in range(5000):
        r=F(rng.randrange(0,200),100); t=r+F(rng.randrange(0,200),100)
        peak=F(3,4); z=max(r,peak)
        upper=max(F(0),z**3-z**4)
        assert max(F(0),t**3-t**4)<=upper
        # When r<=3/4, exact global maximum is 27/256.
        assert upper<=F(27,256)
        count+=2
    return count

def audit(p):
    p=Path(p); sha=hashlib.sha256(p.read_bytes()).hexdigest()
    with zipfile.ZipFile(p) as z:
        assert z.testzip() is None
        raw=z.read('fourier-checkpoints.npz')
    npzsha=hashlib.sha256(raw).hexdigest(); data=np.load(io.BytesIO(raw)); rows=[]
    for name in data.files:
        u=data[name]; n=u.shape[1]; k=ft.fftfreq(n,1/n); ks=[k[:,None,None],k[None,:,None],k[None,None,:]]; k2=sum(x*x for x in ks)
        modal=np.sum(abs(u)**2,axis=0); X=VOL*float((k2*k2*modal).sum()); Y=VOL*float((k2*modal).sum());
        # Estimate actual cubic support; do not treat tiny modes as exact zeros.
        support=modal>modal.max()*1e-28
        maxmode=max(float(np.max(np.abs(ks[i]*support))) for i in range(3))
        for m in (8,16,32):
            mask=k2>=m*m; eh=.5*VOL*float(modal[mask].sum()); yh=VOL*float((k2[mask]*modal[mask]).sum()); xh=VOL*float((k2[mask]**2*modal[mask]).sum());
            def S(i,j):return ft.ifftn(.5j*(ks[j]*u[i]+ks[i]*u[j])*mask,workers=2).real*n**3
            a,b,c=S(0,0),S(1,1),S(2,2); d,e,f=S(0,1),S(0,2),S(1,2)
            h=-8*VOL*float(np.mean(a*b*c+2*d*e*f-a*f*f-b*e*e-c*d*d))
            s2=VOL*float(np.mean(a*a+b*b+c*c+2*(d*d+e*e+f*f)))
            del a,b,c,d,e,f
            rows.append(dict(n=n,name=name,m=m,E_h=eh,Y_h=yh,X_h=xh,Y=Y,X=X,H=h,H_over_nuX=h/(NU*X),energy_enstrophy_product=2*eh*yh/NU**4,cauchy_ratio=yh*yh/(2*eh*xh) if eh*xh else 0.,strain_norm_rel=abs(2*s2-yh)/max(yh,1e-30),max_mode_diagnostic=maxmode))
        print(n,name,'done',flush=True)
    return dict(path=p.name,sha256=sha,npz_sha256=npzsha,rows=rows)
if __name__=='__main__':
    data=dict(scope='T3 physical domain integrals, original-grid snapshot quadrature; no R3 Sobolev constant used, no continuous-time sign',rational_checks=algebra(),archives=[audit(p) for p in sys.argv[1:]])
    Path(__file__).with_name('tail_reserve_gate_results.json').write_text(json.dumps(data,indent=2)+'\n')
    rows=[r for a in data['archives'] for r in a['rows']]; print('rows',len(rows),'max_cauchy',max(r['cauchy_ratio'] for r in rows),'max_nonempty_strain_error',max(r['strain_norm_rel'] for r in rows if r['Y_h']>1e-12),'max_H_over_nuX',max(r['H_over_nuX'] for r in rows))
    for a in data['archives']:
        print(a['path'],[(r['m'],r['energy_enstrophy_product'],r['H_over_nuX']) for r in a['rows'][-3:]])
