"""Static spectral shear-channel audit; periodic means, no DNS evolution."""
import numpy as np
import json, random
from fractions import Fraction as F
from pathlib import Path

KAPPA=np.sqrt(2/27); NU=.015; K=1.5; M=2.0

def algebra():
    rng=random.Random(20261216)
    def outer(a,b): return [[x*y for y in b] for x in a]
    def dot(a,b): return sum(x*y for x,y in zip(a,b))
    def matvec(A,b): return [dot(row,b) for row in A]
    def inner(A,B): return sum(dot(a,b) for a,b in zip(A,B))
    def symmat():
        A=[[F(0) for _ in range(3)] for _ in range(3)]
        for i in range(3):
            for j in range(i,3): A[i][j]=A[j][i]=F(rng.randint(-8,8),rng.randint(1,7))
        return A
    count=0
    for _ in range(500):
        x=[F(rng.randint(-7,7)) for _ in range(3)]
        if not any(x): x[0]=F(1)
        k2=dot(x,x)
        def trans(v): return [v[i]-x[i]*dot(x,v)/k2 for i in range(3)]
        def proj(A):
            y=trans(matvec(A,x)); return [[(x[i]*y[j]+y[i]*x[j])/k2 for j in range(3)] for i in range(3)]
        A,B=symmat(),symmat(); PA,PB=proj(A),proj(B); y=trans(matvec(A,x)); I=[[F(int(i==j)) for j in range(3)] for i in range(3)]
        assert proj(PA)==PA; assert inner(PA,B)==inner(A,PB)
        assert inner(PA,PA)==2*dot(y,y)/k2
        assert inner(PA,PA)<=inner(A,A)
        assert proj(I)==[[0]*3 for _ in range(3)]
        assert inner(PA,PB)==inner(A,PB)
        count+=6
    return count

def chi(r):
    z=np.clip(r,1,2)
    a=np.exp(-1/np.maximum(2-z,1e-12)); b=np.exp(-1/np.maximum(z-1,1e-12))
    return a/(a+b)

def audit(n):
    ax=(0,1,2); fft=lambda a:np.fft.fftn(a,axes=ax); inv=lambda a:np.fft.ifftn(a,axes=ax).real
    x=2*np.pi*np.arange(n)/n
    X=np.stack(np.meshgrid(x,x,x,indexing='ij'),-1); xx,yy,zz=np.moveaxis(X,-1,0)
    k=np.stack(np.meshgrid(*([np.fft.fftfreq(n,1/n)]*3),indexing='ij'),-1)
    k2=np.sum(k*k,-1); kr=np.sqrt(k2); nhat=np.divide(k,kr[...,None],out=np.zeros_like(k),where=kr[...,None]>0)
    sig=1-chi(kr/M); root=np.sqrt(sig); weight=kr*root
    def transverse(A):
        y=np.einsum('...ij,...j->...i',A,nhat)
        return y-nhat*np.sum(y*nhat,-1)[...,None]
    def projection(A):
        y=transverse(A); return y[..., :,None]*nhat[...,None,:]+nhat[..., :,None]*y[...,None,:]
    def norm(a): return float(np.sum(np.abs(a)**2)/n**6)
    def inner(a,b): return float(np.real(np.vdot(a,b))/n**6)
    def curl_bump(c,d):
        b=np.prod(((1+np.cos(X-np.asarray(c)))/2)**3,axis=-1)
        return inv(1j*fft(b)[...,None]*np.cross(k,np.asarray(d)))
    tg=np.stack([np.sin(xx)*np.cos(yy)*np.cos(zz)+.3*np.sin(2*yy)+.17*np.sin(zz),
                 -np.cos(xx)*np.sin(yy)*np.cos(zz)+.4*np.sin(2*zz)+.13*np.cos(xx),
                 .2*np.sin(2*xx)+.11*np.cos(yy)],-1)
    curls=curl_bump([1.2,2,2.4],[0,0,1])+curl_bump([4.1,3.8,3.4],[1,1,0])
    rows=[]
    for name,u in [('polynomial',tg),('two_curls',curls)]:
        uh=fft(u); wh=uh*(kr>K)[...,None]; w=inv(wh)
        G=inv(1j*uh[..., :,None]*k[...,None,:]); S=(G+G.swapaxes(-1,-2))*.5
        psi=KAPPA*np.linalg.norm(S,axis=(-1,-2))
        U=np.divide(KAPPA*S,psi[...,None,None],out=np.zeros_like(S),where=psi[...,None,None]>1e-14)
        Sh=fft(S); gs=inv(1j*Sh[...,None]*k[...,None,None,:]);
        gp=np.divide(KAPPA**2*np.einsum('...ij,...ijm->...m',S,gs),psi[...,None],out=np.zeros_like(k),where=psi[...,None]>1e-14)
        gp2=np.sum(gp*gp,-1); ori=np.maximum(0,KAPPA**2*np.sum(gs*gs,axis=(-1,-2,-3))-gp2)
        Th=fft(w[..., :,None]*w[...,None,:]); PT=projection(Th)
        b=weight[...,None,None]*PT; B=norm(b)
        divh=1j*np.einsum('...ij,...j->...i',Th,k)
        long=nhat*np.sum(divh*nhat,-1)[...,None]; Nh=divh-long
        raw_action=norm(root[...,None]*Nh)
        op=1j*Nh[..., :,None]*k[...,None,:]; op=.5*(op+op.swapaxes(-1,-2))
        high=inv(sig[...,None,None]*op)
        for frac in (.02,.1,.25):
            L=float(np.quantile(psi,1-frac)); q=np.maximum(psi-L,0); mask=psi>L
            Q=q[...,None,None]*U; Qh=fft(Q); PQ=projection(Qh); a=weight[...,None,None]*PQ
            Ds=norm(a); Gspec=norm(kr[...,None,None]*Qh)
            ratio=np.divide(q,psi,out=np.zeros_like(q),where=psi>0)
            Drad=float(np.mean(mask*gp2)); Dgeo=float(np.mean(ratio*ori)); D=Drad+Dgeo
            Gchain=Drad+float(np.mean(ratio**2*ori)); gap=D-Gchain
            c=inner(a,b)/np.sqrt(Ds*B) if Ds*B>0 else 0.
            Wproj=KAPPA*.5*inner(a,b); Wdirect=-KAPPA*np.mean(np.sum(Q*high,axis=(-1,-2)))
            cplus=max(c,0.); rhs=KAPPA**2/(4*NU)*B*cplus**2
            # eta=1/4: W-(nu/4) Ds <= kappa^2/(4nu) B c_+^2
            Wreverse=KAPPA*.5*inner(-a,b); rhs_reverse=KAPPA**2/(4*NU)*B*max(-c,0.)**2
            sq=NU/4*norm(a-KAPPA/NU*b)
            square_error=abs(Wproj-NU/4*Ds-(-sq+KAPPA**2/(4*NU)*B))
            rows.append(dict(n=n,field=name,frac=frac,L=L,Z=float(np.mean(q*q)),W=Wdirect,c=float(c),Ds=Ds,B=B,D=D,Drad=Drad,Dgeo=Dgeo,Gspec=Gspec,Gchain=Gchain,gap=gap,share_spec=Ds/Gspec if Gspec else 0,share_D=Ds/D if D else 0,identity_error=abs(Wproj-Wdirect),action_error=abs(B-2*raw_action),square_error=square_error,young_margin=rhs-(Wproj-NU/4*Ds),young_margin_reverse=rhs_reverse-(Wreverse-NU/4*Ds),projection_margin=Gspec-Ds,spectral_chain_rel=(Gspec-Gchain)/Gchain if Gchain else 0))
    return rows

if __name__=='__main__':
    rows=sum([audit(n) for n in (25,33,49)],[])
    summary={'exact_rational_checks':algebra(),'panels':len(rows),'max_identity_error':max(r['identity_error'] for r in rows),'max_action_error':max(r['action_error'] for r in rows),'max_square_error':max(r['square_error'] for r in rows),'min_young_margin_both_signs':min(min(r['young_margin'],r['young_margin_reverse']) for r in rows),'min_projection_margin':min(r['projection_margin'] for r in rows),'min_chain_gap':min(r['gap'] for r in rows),'max_abs_spectral_chain_relative_difference':max(abs(r['spectral_chain_rel']) for r in rows),'rows':rows}
    out=Path(__file__).with_name('shared_shear_results.json'); out.write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps({k:v for k,v in summary.items() if k!='rows'},indent=2))
    for r in rows:
        if r['frac']==.1: print({k:r[k] for k in ('n','field','W','c','share_spec','share_D','spectral_chain_rel')})
