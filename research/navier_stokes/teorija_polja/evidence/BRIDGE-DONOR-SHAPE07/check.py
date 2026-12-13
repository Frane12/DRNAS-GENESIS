"""Exact scalar regression and archived spectral geometry; not a PDE certificate."""
from fractions import Fraction as F
from pathlib import Path
import random, json, zipfile, io, hashlib, argparse
A=F(785,784); C=A+F(1,8); cap=F(351,1000); a0=F(18990617,5898240)
lo=F(25695,100000); hi=F(25696,100000); sqhi=F(50692,100000)
p=lambda b:b*b+(C+3)*b-C
assert p(lo)<0<p(hi) and sqhi*sqhi>hi
assert (C-lo)*sqhi/(1+lo)<cap
assert (A+F(1,16))/4<cap and (C-1)/2<cap
pay=a0*cap/2
assert pay==F(740634063,1310720000)
oldpay=a0*F(83,72)/4
positive=lambda x:max(F(0),x)
g=lambda b:positive(A+b-2*positive(b-F(1,16)))
rng=random.Random(41607)
scalar_cases=2000; scalar_sign=0
for _ in range(scalar_cases):
    p0=F(rng.randrange(0,1001),1000); s=2*p0/(1+p0*p0); v=(1-p0*p0)/(1+p0*p0); t=s*s
    sig=F(rng.randrange(1,1001),1000); b=F(rng.randrange(1,4001),1000)
    f=sig*s*(b+t)+sig*t*v/14-2*positive(b-F(1,16))
    assert s*s+v*v==1
    assert s*t+t*v/14<=A
    assert f<=sig*(b+A)-2*positive(b-F(1,16))
    assert positive(f)<=sig*g(b)
    threshold=(sig*A+F(1,8))/(2-sig)
    assert threshold>=F(1,16)
    if b>=threshold:
        assert f<=0;scalar_sign+=1
    if b<=1: assert g(b)**2*b<=cap*cap*(1+b)**2
    else: assert g(b)<=2*cap
# Realizable radial measures: scale radii through low, intermediate, and high bands.
radial_cases=2000; low_b=0; nonzero=0; min_slack=None
for i in range(radial_cases):
    k=F(rng.randrange(1,101),10)
    rad=[k*F(rng.randrange(1,2001),1000)*(F(1,8) if i%3==0 else F(1,2) if i%3==1 else 2) for _ in range(12)]
    eps=[F(rng.randrange(1,101),100) for _ in rad]
    H=sum(r**3*e/(r*r+k*k) for r,e in zip(rad,eps));BH=sum(r**5*e/(r*r+k*k) for r,e in zip(rad,eps));Z=sum(r*r*e for r,e in zip(rad,eps));b=BH/(k*k*H);z=Z/(k*H)
    assert z>=2
    if b<=1: assert z*z*b>=(1+b)**2;low_b+=1
    assert g(b)<=cap*z
    ell=sum(r**3*k*k*e/(r*r+k*k)**2 for r,e in zip(rad,eps))/H
    assert b>=1/ell-1
    nonzero+=g(b)>0
    slack=cap*z-g(b);min_slack=slack if min_slack is None else min(min_slack,slack)
parser=argparse.ArgumentParser();parser.add_argument('archive_dir',type=Path,nargs='?',default=Path('/mnt/data'));parser.add_argument('--exact-only',action='store_true');args=parser.parse_args()
exact=dict(scope='exact rational scalar and radial algebra, not a PDE certificate',scalar_cases=scalar_cases,scalar_sign_test_cases=scalar_sign,radial_cases=radial_cases,radial_b_le_1=low_b,radial_nonzero_envelope=nonzero,radial_min_slack=float(min_slack),cap=str(cap),payment=str(pay),payment_decimal=float(pay),reduction=1-float(pay/oldpay))
if args.exact_only:
    Path(__file__).with_name('exact_result.json').write_text(json.dumps(exact,indent=2)+'\n')
    print('SHAPE07_EXACT_PASS',json.dumps(exact,sort_keys=True));raise SystemExit(0)
import numpy as np
from scipy.fft import fftfreq, rfftfreq
rows=[]
for path in sorted(args.archive_dir.glob('unified01_*.zip')):
    with zipfile.ZipFile(path) as zf:
        assert zf.testzip() is None
        trace=json.loads(zf.read('trace.json'));a=np.load(io.BytesIO(zf.read('final_field.npz')));u=a['u'];n=int(a['n']);nu=float(a['nu']);ks=np.broadcast_arrays(fftfreq(n,1/n)[:,None,None],fftfreq(n,1/n)[None,:,None],rfftfreq(n,1/n)[None,None,:]);r=np.sqrt(sum(t*t for t in ks));wt=np.ones(n//2+1);wt[1:-1]=2;e=.5*np.sum(abs(u)**2,axis=0)*wt
        Z=float(np.sum(r*r*e));B=float(np.sum(r**3*e));assert abs(B-trace[-1]['B'])<=1e-8*max(1,B)
        cases=[]
        for k in (2.,4.,6.,8.,12.,trace[-1]['quantile']['K']):
            w=r*r/(r*r+k*k);H=float(np.sum(r*w*e));BH=float(np.sum(r**3*w*e));b=BH/(k*k*H); zz=Z/(k*H);ell=float(np.sum(r*w*(1-w)*e)/H)
            den=(1+b)/np.sqrt(b) if b<=1 else 2.; gv=max(0.,float(A)+b-2*max(0.,b-1/16));ratio=gv/zz
            assert zz+1e-10>=den and ratio<=float(cap)+1e-12
            # Diagnostic of an upper envelope at sigma=1, NOT physical renewal or proof of smallness.
            cases.append(dict(k=float(k),b=b,Z_over_kH=zz,lower_shape=float(den),ell=ell,envelope_ratio=ratio,shape_slack=zz-float(den),H_over_nu2=H/nu**2))
        rows.append(dict(file=path.name,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),cases=cases))
assert len(rows)==8
cs=[c for row in rows for c in row['cases']]
out=dict(scope='exact scalar and radial algebra, archived periodic final-field geometry only; no new DNS or application of R3 smallness premise',scalar_cases=scalar_cases,scalar_sign_test_cases=scalar_sign,radial_cases=radial_cases,radial_b_le_1=low_b,radial_nonzero_envelope=nonzero,radial_min_slack=float(min_slack),archive_fields=len(rows),archive_cases=len(cs),archive_b_le_1=sum(c['b']<=1 for c in cs),archive_max_envelope_ratio=max(c['envelope_ratio'] for c in cs),archive_min_shape_slack=min(c['shape_slack'] for c in cs),cap=str(cap),payment=str(pay),payment_decimal=float(pay),reduction=1-float(pay/oldpay),results=rows)
Path(__file__).with_name('result.json').write_text(json.dumps(out,indent=2)+'\n')
print({k:v for k,v in out.items() if k!='results'})
