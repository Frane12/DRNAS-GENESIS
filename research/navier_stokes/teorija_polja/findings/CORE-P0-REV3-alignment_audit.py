"""Static full nonlinear T3 Fourier audit; spatial means, not DNS or R3 certificate."""
import numpy as np, json
from pathlib import Path
from scipy.fft import fftn, ifftn, fftfreq

def audit(N,case):
    z=2*np.pi*np.arange(N)/N;x,y,z=np.meshgrid(z,z,z,indexing='ij')
    k=np.rint(fftfreq(N)*N);K=np.array(np.meshgrid(k,k,k,indexing='ij'));K2=np.sum(K*K,axis=0)
    def ft(a):return fftn(a,axes=(-3,-2,-1),norm='forward',workers=2)
    def iv(a):return ifftn(a,axes=(-3,-2,-1),norm='forward',workers=2).real
    def proj(a):return a-K*np.divide(np.sum(K*a,axis=0),K2,out=np.zeros_like(a[0]),where=K2>0)
    def cross(a,b):return np.cross(a,b,axisa=0,axisb=0,axisc=0)
    def h2(a):return float(np.sum(abs(a)**2))
    def norm(a):return float(np.mean(np.sum(a*a,axis=0)))
    def hel(z,m,s):return np.array([np.sin(m*z),s*np.cos(m*z),0*z])
    if case=='shear':u=np.array([4*np.sin(3*y),0*x,0*x])
    elif case=='ABC':u=np.array([np.sin(2*z)+np.cos(2*y),np.sin(2*x)+np.cos(2*z),np.sin(2*y)+np.cos(2*x)])
    elif case=='triad':u=3*np.array([np.sin(2*y),0*x,np.sin(2*x)+np.sin(2*x+2*y)])
    elif case=='helical_same':u=hel(z,2,1)+.7*np.array([0*x,np.sin(2*x),np.cos(2*x)])
    elif case=='helical_mixed':u=hel(z,2,1)+.7*np.array([0*x,np.sin(4*x),-np.cos(4*x)])
    elif case=='mixed':
        rng=np.random.default_rng(814);u=np.zeros((3,N,N,N))
        for v in [(1,0,0),(0,1,1),(3,1,0),(2,-3,1),(4,0,1),(1,3,-2),(0,2,4),(2,2,1)]:
            v=np.array(v);a=rng.normal(size=3);a-=v*np.dot(a,v)/np.dot(v,v);c=rng.normal(size=3);c-=v*np.dot(c,v)/np.dot(v,v);ph=v[0]*x+v[1]*y+v[2]*z
            u+=a[:,None,None,None]*np.sin(ph)+c[:,None,None,None]*np.cos(ph)
    else: raise ValueError(case)
    # The analytic input has support |k| <= 5, so discard only roundoff at larger modes.
    bh=proj(ft(u))*(K2>=1.5**2)*(K2<=25);b=iv(bh);wh=1j*cross(K,bh);w=iv(wh)
    grad=np.stack([iv(1j*K[j]*bh) for j in range(3)],axis=1)
    adv=np.einsum('j...,ij...->i...',b,grad);lamb=cross(b,w);lh=ft(lamb);pl=proj(lh);hi=K2>=9
    H=pl*hi;Hadv=-proj(ft(adv))*hi
    J=norm(lamb);Q=h2(H);low=h2(pl*(~hi));long=h2(lh-pl)
    mass=norm(b);Y=norm(w);helity=float(np.mean(np.sum(b*w,axis=0)));alpha=helity/mass if mass else 0;D=norm(w-alpha*b);Dformula=Y-helity**2/mass if mass else 0
    vmax2=float(np.max(np.sum(b*b,axis=0)));local=float(np.mean(np.sum(b*b,axis=0)*np.sum(w*w,axis=0)-np.sum(b*w,axis=0)**2));cap=vmax2*D
    # Grid max is a sampled proxy, not a certified continuum supremum. Inequality valid for the sampled product.
    r=dict(N=N,case=case,Q=Q,J=J,low=low,long=long,alpha=alpha,Y=Y,D=D,cap_sampled=cap,original_sampled=vmax2*Y,force_identity_error=h2(H-Hadv)**.5,projection_balance_error=abs(J-Q-low-long),alignment_identity_error=abs(J-local),variance_error=abs(D-Dformula))
    assert Q<=J+1e-10*max(1,J) and J<=cap+1e-10*max(1,cap)
    assert max(r[t] for t in ['force_identity_error','projection_balance_error','alignment_identity_error','variance_error'])<1e-9
    return r
if __name__=='__main__':
    rows=[audit(N,c) for N in [31,63] for c in ['shear','ABC','triad','helical_same','helical_mixed','mixed']]
    errors={k:max(r[k] for r in rows) for k in ['force_identity_error','projection_balance_error','alignment_identity_error','variance_error']}
    out=dict(scope=__doc__,Lambda=1.5,M=3,rows=rows,max_errors=errors)
    Path(__file__).with_name('alignment_results.json').write_text(json.dumps(out,indent=2)+'\n')
    print(errors)
    for r in rows:
        if r['N']==63:print(r['case'],*[f'{r[k]:.9g}' for k in ['Q','J','long','low','D','Y','cap_sampled']])
