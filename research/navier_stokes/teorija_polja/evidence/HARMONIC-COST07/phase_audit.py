"""Fixed phase controls for helical triads; periodic means, no DNS."""
import numpy as np, json, itertools, math
from pathlib import Path

def run(n, ks, signs, phase):
    ax=(0,1,2); k=np.stack(np.meshgrid(*([np.fft.fftfreq(n,1/n)]*3), indexing='ij'),axis=-1)
    k2=np.sum(k*k,axis=-1); U=np.zeros((n,n,n,3),complex)
    ks=np.array(ks,dtype=int); p=np.linalg.norm(ks,axis=1); x=p*np.array(signs); normal=np.cross(ks[0],ks[1]); normal=normal/np.linalg.norm(normal)
    he=[(np.cross(normal,v/r)+1j*s*normal)/np.sqrt(2) for v,r,s in zip(ks,p,signs)]
    amps=np.array([.6,.8,1.1])*np.exp(1j*np.array([0.,0.,phase])); coeff=np.array(he)*amps[:,None]
    for v,a in zip(ks,coeff):
        U[tuple(v%n)]=a; U[tuple((-v)%n)]=a.conj()
    fft=lambda f:np.fft.fftn(f,axes=ax)/n**3
    inv=lambda f:np.fft.ifftn(f,axes=ax).real*n**3
    dot=lambda a,b:float(np.real(np.vdot(a,b)))
    u=inv(U); curl=inv(1j*np.cross(k,U)); Aw=inv(k2[...,None]*U)
    cross=np.cross(u,curl); H=2*float(np.mean(np.sum(Aw*cross,axis=-1)))
    tri=np.dot(coeff[0],np.cross(coeff[1],coeff[2])); delta=(x[1]-x[0])*(x[2]-x[0])*(x[2]-x[1]); pred=4*delta*tri.real
    e=2*np.sum(abs(amps)**2); Y=2*np.sum(abs(amps)**2*x*x); X=2*np.sum(abs(amps)**2*x**4); hel=2*np.sum(abs(amps)**2*x)
    V=X-Y**2/e; Q=Y-hel**2/e; mu=Y/e; lam=hel/e
    beta=(2*np.sum(abs(amps)**2*x**3)-lam*Y)/Q if Q>1e-14 else 0.
    z=curl-lam*u; y=Aw-mu*u-beta*z; V2=float(np.mean(np.sum(y*y,axis=-1)))
    H2=2*float(np.mean(np.sum(y*np.cross(u,z),axis=-1)))
    G=np.stack([u,curl,Aw],axis=-1).reshape(-1,3)
    gram=(G.T@G)/n**3; det=float(np.linalg.det(gram)); gram_err=abs(det-e*Q*V2)
    # full, untruncated Galerkin-free instantaneous NS operator at modes supported on the polynomial;
    # products resolved on both grids; the negative control compares tangents, not a time solution.
    nh=fft(cross); long=np.divide(np.sum(nh*k,axis=-1),k2,out=np.zeros(k2.shape,complex),where=k2>0); N=nh-long[...,None]*k
    Ut=N-.015*k2[...,None]*U
    ct=np.array([Ut[tuple(v%n)] for v in ks]); ad=np.array([np.vdot(h,a) for h,a in zip(he,ct)])
    tri_dot=sum(np.prod([amps[j] if j!=i else ad[j] for j in range(3)]) for i in range(3))*np.dot(he[0],np.cross(he[1],he[2]))
    nd=np.array([np.vdot(h,N[tuple(v%n)]) for h,v in zip(he,ks)])
    src=sum(np.prod([amps[j] if j!=i else nd[j] for j in range(3)]) for i in range(3))*np.dot(he[0],np.cross(he[1],he[2]))
    phase_rate=float(np.imag(np.sum(ad/amps))); phase_nl=float(np.imag(np.sum(nd/amps)))
    return dict(n=n,signs=list(signs),phase=float(phase),e=float(e),Y=float(Y),X=float(X),hel=float(hel),V=float(V),Q=float(Q),V2=V2,H=H,H_tri=float(pred),H_projected=H2,gram_error=gram_err,triad_clock_error=float(abs(tri_dot+.015*sum(p*p)*tri-src)),phase_clock_error=abs(phase_rate-phase_nl),phase_rate=phase_rate,theta2=V2/X,radial=V/X,curl_defect=Q/Y,pointwise_bound=2*np.max(np.linalg.norm(u,axis=-1))*np.sqrt(max(0,Q*V2)))

if __name__=='__main__':
    ks=[(1,0,0),(0,2,0),(-1,-2,0)]
    rows=[run(n,ks,s,t) for n in (17,25) for s in ((1,1,1),(1,-1,1),(1,1,-1)) for t in (0,np.pi/2,np.pi,-np.pi/2)]
    summary=dict(panels=len(rows),max_tri_error=max(abs(r['H']-r['H_tri']) for r in rows),max_projection_error=max(abs(r['H']-r['H_projected']) for r in rows),max_gram_error=max(r['gram_error'] for r in rows),max_triad_clock_error=max(r['triad_clock_error'] for r in rows),max_phase_clock_error=max(r['phase_clock_error'] for r in rows),min_bound_margin=min(r['pointwise_bound']-abs(r['H']) for r in rows),rows=rows)
    Path(__file__).with_name('phase_results.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps({k:v for k,v in summary.items() if k!='rows'},indent=2)); print(json.dumps([r for r in rows if r['n']==25 and r['signs']==[1,-1,1]],indent=2))
