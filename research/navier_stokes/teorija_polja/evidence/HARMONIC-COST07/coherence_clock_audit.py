"""Static full projected NS coherence tangent on T^3, not DNS."""
import json
from pathlib import Path
import numpy as np
kappa=np.sqrt(2/27); nu=.015

def theta(r):
    p=np.zeros_like(r); dp=np.zeros_like(r); p[r>=2]=1
    m=(r>1)&(r<2); x=r[m]
    a=np.exp(-1/(x-1)); b=np.exp(-1/(2-x)); y=a/(a+b)
    p[m]=y; dp[m]=y*(1-y)*((x-1)**-2+(2-x)**-2)
    return p,dp

def clip(s,L,delta):
    x=s-L; q=np.maximum(x,0); d=(x>0).astype(float)
    if delta:
        m=(x>0)&(x<delta); z=x[m]/delta
        q[m]=delta*(6*z**3-8*z**4+3*z**5); d[m]=18*z**2-32*z**3+15*z**4
    return q,d

def audit(n):
    ax=(0,1,2); fft=lambda a:np.fft.fftn(a,axes=ax)/n**3; inv=lambda a:np.fft.ifftn(a,axes=ax).real*n**3
    x=np.arange(n)*2*np.pi/n; X=np.stack(np.meshgrid(x,x,x,indexing='ij'),-1); xx,yy,zz=np.moveaxis(X,-1,0)
    k=np.stack(np.meshgrid(*([np.fft.fftfreq(n,1/n)]*3),indexing='ij'),-1); r2=np.sum(k*k,-1); r=np.sqrt(r2)
    nh=np.divide(k,r[...,None],out=np.zeros_like(k),where=r[...,None]>0)
    def P(v):return v-nh*np.sum(v*nh,-1)[...,None]
    def C(A):
        y=P(np.einsum('...ij,...j->...i',A,nh)); return nh[..., :,None]*y[...,None,:]+y[..., :,None]*nh[...,None,:]
    def grad(h):return inv(1j*h[..., :,None]*k[...,None,:])
    def sym(a):return (a+a.swapaxes(-1,-2))*.5
    def inn(a,b):return float(np.real(np.vdot(a,b)))
    def norm(a):return np.sqrt(max(0,inn(a,a)))
    def outer(a,b):return a[..., :,None]*b[...,None,:]
    def polar(S):
        psi=kappa*np.linalg.norm(S,axis=(-1,-2)); U=np.divide(kappa*S,psi[...,None,None],out=np.zeros_like(S),where=psi[...,None,None]>1e-14); return psi,U
    def curl(c,d):
        bump=np.prod(((1+np.cos(X-np.asarray(c)))/2)**3,axis=-1)
        return inv(1j*fft(bump)[...,None]*np.cross(k,np.asarray(d)))
    poly=np.stack([np.sin(xx)*np.cos(yy)*np.cos(zz)+.3*np.sin(2*yy)+.17*np.sin(zz),-np.cos(xx)*np.sin(yy)*np.cos(zz)+.4*np.sin(2*zz)+.13*np.cos(xx),.2*np.sin(2*xx)+.11*np.cos(yy)],-1)
    curls=curl([1.2,2,2.4],[0,0,1])+curl([4.1,3.8,3.4],[1,1,0]); rows=[]
    for name,u0 in [('poly',poly),('curls',curls)]:
      for sign in (1,-1):
        u=sign*u0; uh=fft(u); G=grad(uh); S=sym(G); psi,U=polar(S)
        advh=fft(np.einsum('...j,...ij->...i',u,G)); Nh=P(advh)
        un=-Nh; uv=-nu*r2[...,None]*uh; ut=un+uv
        Sn,Sv=sym(grad(un)),sym(grad(uv))
        psrc=np.einsum('...ij,...ji->...',G,G); ph=np.divide(fft(psrc),r2,out=np.zeros(r2.shape,complex),where=r2>0); Hp=inv(-ph[...,None,None]*k[..., :,None]*k[...,None,:])
        pressure_err=float(np.max(np.abs(sym(grad(Nh))-sym(grad(advh))-Hp)))
        Y=inn(G,G)/n**3; Ydot=2*inn(G,grad(ut))/n**3; K,M=1.5,2.; Kd=K*Ydot/(60*Y); Md=M*Ydot/(12*Y)
        hk,dhk=theta(r/K); hkd=dhk*(-r*Kd/K**2); hm,dhm=theta(r/M); hmd=dhm*(-r*Md/M**2)
        w=inv(hk[...,None]*uh); T=outer(w,w)
        def dT(v):return outer(v,w)+outer(w,v)
        Tn,Tv,Tf=dT(inv(hk[...,None]*un)),dT(inv(hk[...,None]*uv)),dT(inv(hkd[...,None]*uh))
        for frac in (.10,.25):
          sv=np.sort(np.unique(psi.ravel())); j=max(1,min(len(sv)-1,np.searchsorted(sv,np.quantile(psi,1-frac)))); L=float((sv[j]+sv[j-1])/2)
          for mode in ('raw_bounded','smooth_full'):
            delta=0. if mode=='raw_bounded' else .025*float(np.max(psi)); cut=(r<=7.5) if not delta else np.ones_like(r,dtype=bool)
            mul=r*hm*cut; mdot=r*hmd*cut
            def A0(H):return mul[...,None,None]*C(fft(H))
            def Ad(H):return mdot[...,None,None]*C(fft(H))
            q,dq=clip(psi,L,delta); Q=q[...,None,None]*U; ratio=np.divide(q,psi,out=np.zeros_like(q),where=psi>1e-14)
            def dQ(V):
                par=np.sum(U*V,axis=(-1,-2))[...,None,None]*U
                return kappa*(dq[...,None,None]*par+ratio[...,None,None]*(V-par))
            a,b=A0(Q),A0(T); A,B=norm(a),norm(b); e,f=a/A,b/B; c=inn(e,f); p=inn(e,b)
            an,av,am=A0(dQ(Sn)),A0(dQ(Sv)),Ad(Q); bn,bv,bm=A0(Tn),A0(Tv),A0(Tf)+Ad(T)
            at,bt=an+av+am,bn+bv+bm
            def cdot(da,db):return inn(f-c*e,da)/A+inn(e-c*f,db)/B
            def pdot(da,db):return inn(e,db)+inn(b-p*e,da)/A
            cn,cv,cm=cdot(an,bn),cdot(av,bv),cdot(am,bm); total=cdot(at,bt)
            ah,bh=-nu*r2[...,None,None]*a,-nu*r2[...,None,None]*b
            heat=cdot(ah,bh); defect=cdot(av-ah,bv-bh)
            re,rf=r[...,None,None]*e,r[...,None,None]*f
            heat2=-nu*(2*inn(re,rf)-c*(norm(re)**2+norm(rf)**2)); pt=pdot(at,bt)
            dose_direct=2*inn(b,bt)*max(c,0)**2+2*B**2*max(c,0)*total
            def value(h):
                hh=uh+h*ut; pp,UU=polar(sym(grad(hh))); qq,_=clip(pp,L,delta); ww=inv(theta(r/(K+h*Kd))[0][...,None]*hh)
                mm=r*theta(r/(M+h*Md))[0]*cut; aa=mm[...,None,None]*C(fft(qq[...,None,None]*UU)); bb=mm[...,None,None]*C(fft(outer(ww,ww)))
                ee=aa/norm(aa); ff=bb/norm(bb); return inn(ee,ff),inn(ee,bb)
            errs=[]; perrs=[]
            for h in (2e-5,1e-5,5e-6):
                cp,pp=value(h); cc,pm=value(-h); errs.append(abs((cp-cc)/(2*h)-total)); perrs.append(abs((pp-pm)/(2*h)-pt))
            rows.append(dict(n=n,field=name,sign=sign,frac=frac,mode=mode,c=c,nonlinear=cn,viscous=cv,common_heat=heat,viscous_chain_product=defect,moving_filters=cm,c_dot=total,p=p,p_dot=pt,fd_errors=errs,p_fd_errors=perrs,heat_identity_error=abs(heat-heat2),split_error=abs(total-(cn+heat+defect+cm)),dose_identity_error=abs(dose_direct-2*max(p,0)*pt),pressure_identity_error=pressure_err,K_dot=Kd,M_dot=Md))
    return rows

if __name__=='__main__':
    rows=[]
    for n in (25,33):
        rows.extend(audit(n)); print('grid',n,'panels',len(rows),flush=True)
    summary={'panels':len(rows),'max_fd_errors':[max(r['fd_errors'][i] for r in rows) for i in range(3)],'max_p_fd_errors':[max(r['p_fd_errors'][i] for r in rows) for i in range(3)],'max_heat_identity_error':max(r['heat_identity_error'] for r in rows),'max_split_error':max(r['split_error'] for r in rows),'max_dose_identity_error':max(r['dose_identity_error'] for r in rows),'max_pressure_identity_error':max(r['pressure_identity_error'] for r in rows),'c_positive':sum(r['c']>0 for r in rows),'c_positive_and_increasing':sum(r['c']>0 and r['c_dot']>0 for r in rows),'positive_c_heat_positive':sum(r['c']>0 and r['common_heat']>0 for r in rows),'positive_c_viscous_positive':sum(r['c']>0 and r['viscous']>0 for r in rows),'rows':rows}
    Path(__file__).with_name('coherence_clock_results.json').write_text(json.dumps(summary,indent=2,default=lambda x:x.item())+'\n')
    print(json.dumps({k:v for k,v in summary.items() if k!="rows"},indent=2,default=lambda x:x.item())); print(json.dumps([r for r in rows if r['n']==33 and r['frac']==.1 and r['mode']=='raw_bounded'],indent=2))
