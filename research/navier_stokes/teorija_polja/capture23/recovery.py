import argparse, json, math, importlib.util
from pathlib import Path
import numpy as np
p=Path(__file__).resolve().parents[1]/'capture22'/'adversarial.py'
s=importlib.util.spec_from_file_location('adv',p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m)
b=m.b
def run(src,n,T,out):
    data=np.load(src);nu=float(data['nu']);a=m.transfer(data['a'],n)
    k,q,safe=b.grid(n);keep=np.max(abs(k),axis=0)<n/3
    assert np.max(abs(a[:,~keep]))<1e-10
    def proj(a):return b.project(a,k,safe)*keep
    def rhs(a):return proj(b.fft(b.cross(b.inv(a),b.inv(b.curl(a,k)))))-nu*q*a
    pad=m.m.Padded(n);t=0.;rows=[];steps=0;next_sample=0.;sample=T/100
    while True:
        if t>=next_sample-1e-12 or t>=T-1e-12:
            f=pad(a,nu);g=m.m.jet(a,k,q,safe,nu,keep)
            f['t']=t
            if 'C' in f:
                f['defect']=abs(f['C']-g['C'])/max(1.,abs(f['C']),abs(g['C']))
                f['gal_C']=g['C'];f['gal_drift']=g['drift']
            rows.append(f);next_sample=min(T,next_sample+sample)
        if t>=T-1e-12:break
        u=b.inv(a);speed=float(np.max(np.sqrt((u*u).sum(0))))
        dt=min(.002,.2*(2*np.pi/n)/max(speed,1e-12),.4/(nu*max(q[keep])),T-t,max(next_sample-t,1e-14))
        f=rhs(a);g=rhs(a+dt*f/2);h=rhs(a+dt*g/2);j=rhs(a+dt*h)
        a=proj(a+dt*(f+2*g+2*h+j)/6);t+=dt;steps+=1
        assert np.isfinite(a).all() and steps<200000
    assert rows[0]['C']<0 and rows[0]['drift']<0
    pos=neg=0.;turn=None;end=None;err=0.
    for x,y in zip(rows,rows[1:]):
        if 'C' not in y or 'C' not in x:
            end=y['t'];break
        dt=y['t']-x['t']
        pos+=dt*(max(x['gal_C'],0)+max(y['gal_C'],0))/2
        neg+=dt*(min(x['gal_C'],0)+min(y['gal_C'],0))/2
        err=max(err,abs(y['gal_drift']-rows[0]['gal_drift']-pos-neg))
        if turn is None and y['drift']>=0:turn=y['t']
    o=dict(n=n,nu=nu,T=T,steps=steps,initial=rows[0],turn_sample=turn,first_inactive_sample=end,
        gal_positive_curvature_integral=pos,gal_negative_curvature_integral=neg,gal_quadrature_error=err,
        max_Z=max(x['Z'] for x in rows),final=rows[-1],status='FINITE_NUMERICAL_TEST')
    out.mkdir(parents=True,exist_ok=True)
    (out/'history.json').write_text(json.dumps(rows,default=lambda x:x.item(),allow_nan=False))
    (out/'summary.json').write_text(json.dumps(o,default=lambda x:x.item(),allow_nan=False))
    print(json.dumps(o,default=lambda x:x.item(),allow_nan=False))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--src',type=Path,required=True);p.add_argument('--n',type=int,required=True);p.add_argument('--T',type=float,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();run(a.src,a.n,a.T,a.out)
