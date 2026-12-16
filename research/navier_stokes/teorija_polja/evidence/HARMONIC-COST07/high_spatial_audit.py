import json
from itertools import combinations_with_replacement
import numpy as np

KAPPA = np.sqrt(2/27)
K, M = 1.5, 2.0
PAIRS = list(combinations_with_replacement(range(3), 2))

def chi(r):
    z = np.clip(r, 1, 2)
    a = np.exp(-1/np.maximum(2-z, 1e-12))
    b = np.exp(-1/np.maximum(z-1, 1e-12))
    return a/(a+b)

def audit(n):
    ax = (0, 1, 2)
    fft = lambda a: np.fft.fftn(a, axes=ax)
    inv = lambda a: np.fft.ifftn(a, axes=ax).real
    x = 2*np.pi*np.arange(n)/n
    X = np.stack(np.meshgrid(x, x, x, indexing='ij'), -1)
    k = np.stack(np.meshgrid(*([np.fft.fftfreq(n, 1/n)]*3), indexing='ij'), -1)
    r2 = np.sum(k*k, axis=-1); r = np.sqrt(r2)
    d = lambda c: np.linalg.norm((X-np.asarray(c)+np.pi)%(2*np.pi)-np.pi, axis=-1)
    d0 = d([0,0,0]); ca, cb = [1.2,2,2.4], [4.1,3.8,3.4]
    def curl_bump(c, direction):
        b = np.prod(((1+np.cos(X-np.asarray(c)))/2)**3, axis=-1)
        bh = fft(b)
        return inv(1j*bh[...,None]*np.cross(k, np.asarray(direction)))
    a, b = curl_bump(ca, [0,0,1]), curl_bump(cb, [1,1,0])
    xx, yy, zz = np.moveaxis(X, -1, 0)
    tg = np.stack([np.sin(xx)*np.cos(yy)*np.cos(zz)+.3*np.sin(2*yy)+.17*np.sin(zz),
                   -np.cos(xx)*np.sin(yy)*np.cos(zz)+.4*np.sin(2*zz)+.13*np.cos(xx),
                   .2*np.sin(2*xx)+.11*np.cos(yy)], -1)
    panels=[]; fields=[]
    wa, wb = np.exp(-d(ca)**2), np.exp(-d(cb)**2)
    weights = np.stack([wa,wb,np.full_like(wa,.15)], -1); weights /= weights.sum(-1,keepdims=True)
    for name,u in [('polynomial',tg),('two_curls',a+b)]:
        uh=fft(u); wh=uh*(r>K)[...,None]; w=inv(wh)
        G=inv(1j*uh[..., :,None]*k[...,None,:]); S=(G+G.swapaxes(-1,-2))/2
        psi=KAPPA*np.linalg.norm(S,axis=(-1,-2)); U=np.divide(KAPPA*S,psi[...,None,None],out=np.zeros_like(S),where=psi[...,None,None]>1e-14)
        T=w[..., :,None]*w[...,None,:]; Th=fft(T)
        divh=1j*np.einsum('...ij,...j->...i',Th,k)
        longitudinal=np.divide(np.sum(divh*k,-1),r2,out=np.zeros(r2.shape,complex),where=r2>0)
        Nh=divh-longitudinal[...,None]*k
        op=1j*Nh[..., :,None]*k[...,None,:]; op=(op+op.swapaxes(-1,-2))/2
        high=inv((1-chi(r/M))[...,None,None]*op)
        if name=='two_curls':
            source_h=fft(T[...,None]*weights[...,None,None,:])
        else: source_h=None
        rows=[]; Qh=[]
        for frac in (.02,.1,.25):
            L=np.quantile(psi,1-frac); Q=np.maximum(psi-L,0)[...,None,None]*U
            direct=-KAPPA*np.mean(np.sum(Q*high,axis=(-1,-2)))
            rows.append(dict(field=name,n=n,frac=frac,direct=direct,near_adv=0.,far_adv=0.,near_p=0.,far_p=0.,band_total=0.))
            Qh.append(fft(Q))
        fields.append((Th,np.stack(Qh,-1),rows,source_h))
        panels.extend(rows)
    core=np.zeros((3,3)); core_direct=0.
    # Finite fields: stress Fourier support |xi| <= 6 sqrt(3) < 16.
    # j>=3 total band action is zero; separate near/far tails are not measured.
    tail_max=max(np.max(np.abs(f[0]*(r>16)[...,None,None]))/n**3 for f in fields)
    for j in range(3):
        lam=M*2**j; band=chi(r/(2*lam))-chi(r/lam)
        dj=2/M*2**(-j/2); mask=chi(d0/dj)
        for a,b in PAIRS:
            wab=1 if a==b else 2
            for i,l in PAIRS:
                wil=1 if i==l else 2
                adv=-.25*(k[...,b]*(a==i)*k[...,l]+k[...,a]*(b==i)*k[...,l]+k[...,b]*(a==l)*k[...,i]+k[...,a]*(b==l)*k[...,i])
                pre=np.divide(k[...,a]*k[...,b]*k[...,i]*k[...,l],r2,out=np.zeros(r2.shape),where=r2>0)
                factor=-KAPPA*wab*wil/n**6
                for Th,Qh,rows,source_h in fields:
                    prod=np.conj(Qh[...,a,b,:])*Th[...,i,l,None]
                    for sym,name in ((adv,'adv'),(pre,'p')):
                        full=band*sym
                        near=fft(inv(full)*mask); far=fft(inv(full)*(1-mask))
                        vals=lambda m: factor*np.real(np.sum(prod*m[...,None],axis=ax))
                        v0,v1,v2=vals(full),vals(near),vals(far)
                        for t,row in enumerate(rows):
                            row['band_total']+=v0[t]; row['near_'+name]+=v1[t]; row['far_'+name]+=v2[t]
                    if source_h is not None:
                        # Source-label x target-label partition, using the full band (not extra work).
                        full=band*(adv+pre)
                        # Recover Q for the top 10% from its transform, partition target.
                        Qab=inv(Qh[...,a,b,1]); qlabels=fft(Qab[...,None]*weights)
                        ss=source_h[...,i,l,:]
                        for c in range(3):
                            for e in range(3):
                                core[c,e]+=factor*np.real(np.sum(np.conj(qlabels[...,c])*full*ss[...,e]))
    for row in panels:
        row['split_residual']=sum(row[x] for x in ('near_adv','far_adv','near_p','far_p'))-row['direct']
        row['band_residual']=row['band_total']-row['direct']
    core_direct=next(row['direct'] for row in panels if row['field']=='two_curls' and row['frac']==.1)
    return dict(n=n,tail_max=tail_max,panels=panels,core_matrix=core.tolist(),core_direct=core_direct,core_residual=float(core.sum()-core_direct))

if __name__=='__main__':
    results=[audit(n) for n in (24,32)]
    print(json.dumps(results,indent=2))
