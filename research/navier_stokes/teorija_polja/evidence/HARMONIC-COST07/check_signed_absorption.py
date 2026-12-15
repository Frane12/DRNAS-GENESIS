"""RECHARGE-CLOSURE10: exact scalar and instantaneous periodic checks.
Not DNS evolution, native SAT, continuum certificate, or R^3 proof.
"""
from fractions import Fraction as Q
import random, json
import numpy as np
from scipy.fft import fftn, ifftn, fftfreq

def rational():
    rng=random.Random(15122026)
    n=24000; cnt={'cases':n,'positive_margin':0,'zero_margin':0,'negative_high_work':0,'ascending_positive_margin':0,'z_zero':0,'violations':0}
    q=lambda lo,hi:Q(rng.randint(lo,hi),rng.randint(1,20))
    for i in range(n):
        nu,e,m,z,slack,d=q(1,50),q(1,40),q(0,100),q(0,100),q(0,40),q(-30,60)
        if i%23==0:z=Q(0)
        if i%41==0:d=Q(1)
        if i%47==0:d=Q(0)
        b=m*z-slack-nu*d*(z*z+e);delta=max(Q(0),d)
        lhs=4*nu*delta*(b+nu*delta*e)
        assert lhs<=m*m
        cnt['positive_margin' if delta>0 else 'zero_margin']+=1
        cnt['negative_high_work']+=d>1
        cnt['z_zero']+=z==0
        if delta>0:
            assert m*m-lhs==(m-2*nu*delta*z)**2+4*nu*delta*slack
            if b>0:
                cnt['ascending_positive_margin']+=1
                den=m*m-4*nu**2*delta**2*e
                assert den>0 and 1/b>=4*nu*delta/den>=4*nu*delta/(m*m)
    return cnt

def field(n,seed):
    x=np.arange(n)*2*np.pi/n; xyz=np.array(np.meshgrid(x,x,x,indexing='ij'))
    X,Y,Z=xyz
    # fixed three-component 2D3C negative/positive controls plus genuine 3D fields
    if seed==0:return np.array([np.sin(Y),np.zeros_like(X),np.sin(X)-np.cos(X)*np.sin(Y)])
    rng=np.random.default_rng(seed);u=np.zeros_like(xyz)
    # fixed 3D modes and random solenoidal amplitudes (no outcome-based selection)
    for kv in np.array([[1,0,1],[0,1,1],[1,1,0],[1,-1,0],[1,1,1],[-1,1,2],[2,1,-1],[0,2,1],[2,0,-1]]):
        a=rng.normal(size=3);a-=kv*np.dot(kv,a)/np.dot(kv,kv)
        c=rng.normal(size=3);c-=kv*np.dot(kv,c)/np.dot(kv,kv)
        ph=np.einsum('i,i...->...',kv,xyz)
        u+=.30*(a[:,None,None,None]*np.cos(ph)+c[:,None,None,None]*np.sin(ph))
    return u

def audit(n,seed):
    u=field(n,seed); axes=(-3,-2,-1)
    k=np.array(np.meshgrid(*([fftfreq(n)*n]*3),indexing='ij'));k2=np.sum(k*k,axis=0)
    ft=lambda a:fftn(a,axes=axes);inv=lambda a:ifftn(a,axes=axes).real
    dot=lambda a,b:np.sum(a*b,axis=0)
    cross=lambda a,b:np.cross(a,b,axisa=0,axisb=0,axisc=0)
    uh=ft(u);q=inv(k2*uh);om=inv(1j*cross(k,uh));div=inv(1j*dot(k,uh))
    E=np.mean(dot(u,u))/2;Y=np.mean(dot(om,om));X=np.mean(dot(q,q));V=q-Y/(2*E)*u
    e=1/(2*E);z=np.sqrt(np.mean(dot(V,V)))/Y;ell=cross(u,om);g=dot(V,ell);P=np.mean(g)
    s=np.sqrt(dot(u,u));assert np.max(np.abs(div))<1e-10
    assert abs(X/Y**2-z*z-e)<1e-10*max(1,X/Y**2)
    Ms=np.array([.03,.1,.3,1.,2.])*np.sqrt(Y)
    rows=[]
    for M in Ms:
        alpha=np.maximum(0.,1-M/np.maximum(s,1e-100));ph=np.mean(alpha*g);pl=np.mean((1-alpha)*g)
        hcross=alpha*ell;cL=np.sqrt(np.mean(dot(hcross,hcross)))/np.sqrt(X)
        m=M/np.sqrt(Y)
        for nu in (.0025,.01,.04):
            b=(P-nu*X)/Y**2;d=max(0.,1-ph/(nu*X));dl=max(0.,1-cL/nu)
            bound=4*nu*d*(b+nu*d*e);scale=max(1.,m*m,abs(bound));viol=max(0.,bound-m*m)/scale
            assert viol<1e-10 and d+1e-12>=dl
            gap=m*m-bound;defect=0.
            if d>0:
                target=(m-2*nu*d*z)**2+4*nu*d*(m*z-pl/Y**2)
                defect=abs(gap-target)/max(1.,abs(gap),abs(target));assert defect<1e-10
            frac=4*nu*d*b/m**2 if b>0 else None
            assert frac is None or frac<=1+1e-10
            rows.append(dict(M_over_sqrtY=float(m),nu=nu,b=float(b),signed_margin=float(d),lamb_margin=float(dl),signed_fraction=float(frac) if frac is not None else None,defect=float(defect),violation=float(viol),split_error=float(abs(P-pl-ph))))
    return dict(N=n,seed=seed,E=float(E),Y=float(Y),X=float(X),P=float(P),div=float(np.max(np.abs(div))),rows=rows)

def main():
    rat=rational();fields=[audit(n,s) for n in (24,48,96) for s in (0,71,89,101)]
    allrows=[r for f in fields for r in f['rows']]; asc=[r for r in allrows if r['b']>0]
    errors=[]
    for s in (0,71,89,101):
        a,b=[next(f for f in fields if f['N']==n and f['seed']==s) for n in (48,96)]
        errors.extend(abs(x['signed_margin']-y['signed_margin']) for x,y in zip(a['rows'],b['rows']))
    summary=dict(scope='rational algebra + instantaneous T3 normalized fields; no DNS evolution or R3 certificate',rational=rat,field_count=len(fields),field_checks=len(allrows),ascending_checks=len(asc),ascending_positive_signed=sum(r['signed_margin']>0 for r in asc),ascending_positive_lamb=sum(r['lamb_margin']>0 for r in asc),max_scaled_identity_defect=max(r['defect'] for r in allrows),max_positive_defect=max(r['violation'] for r in allrows),max_split_error=max(r['split_error'] for r in allrows),max_margin_change_48_96=max(errors),max_divergence=max(f['div'] for f in fields))
    print(json.dumps(summary,indent=2));return dict(summary=summary,fields=fields)
if __name__=='__main__':
    from pathlib import Path
    out=main();Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2,allow_nan=False))
