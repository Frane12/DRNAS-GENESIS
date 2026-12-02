"""NS-GRAV-16: unforced, dealiased periodic Fourier-Galerkin NS.
No artificial vorticity cap. Finite-resolution numerical diagnostics only.
"""
import sys,json,time
from pathlib import Path
import numpy as np
from scipy.fft import rfftn,irfftn,fftfreq,rfftfreq

def run(N,case,dt,T,nu=.01):
    x=np.arange(N)*2*np.pi/N; X,Y,Z=np.meshgrid(x,x,x,indexing='ij',sparse=True)
    k=np.array(np.broadcast_arrays((fftfreq(N)*N)[:,None,None],(fftfreq(N)*N)[None,:,None],(rfftfreq(N)*N)[None,None,:]))
    k2=(k*k).sum(0);safe=np.where(k2==0,1,k2);mask=np.max(abs(k),axis=0)<N/3;mask[0,0,0]=False
    w=np.ones(N//2+1);w[1:-1]=2;w=w[None,None,:]/N**6
    fft=lambda u:rfftn(u,axes=(-3,-2,-1));ifft=lambda a:irfftn(a,s=(N,N,N),axes=(-3,-2,-1))
    def cross(a,b):return np.stack([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
    def proj(a):return (a-k*np.sum(k*a,axis=0)/safe)*mask
    def curl(a):return 1j*cross(k,a)
    def em(a):return .5*np.sum(abs(a)**2,axis=0)*w
    cuts=np.array([2,4,8]); bands=[k2>r*r for r in cuts]
    # For integer wave numbers, Z=sum_m E_{|k|^2>m}. All resolved cutoffs.
    shell=np.rint(k2).astype(int); M=int(shell[mask].max()); alltail=lambda x: np.cumsum(np.bincount(shell[mask],weights=x[mask],minlength=M+1)[::-1])[::-1][1:]
    # alltail index m contains sum of shell energies/fluxes for shell>m.
    def rhs(a):
        n=proj(fft(cross(ifft(a),ifft(curl(a)))))
        tr=np.real(np.sum(a.conj()*n,axis=0))*w;d=2*nu*k2*em(a)
        return n-nu*k2*a,np.r_[d.sum(),*[tr[b].sum() for b in bands],*[d[b].sum() for b in bands],*[max(0.,tr[b].sum()) for b in bands],alltail(tr),alltail(d)]
    if case=='TG':u=np.stack([np.sin(X)*np.cos(Y)*np.cos(Z),-np.cos(X)*np.sin(Y)*np.cos(Z),np.zeros((N,N,N))])
    elif case in ('four','minusfour'):
        u=np.zeros((3,N,N,N));sgn=1 if case=='four' else -1
        for kk,amp,kind in [((0,1,1),(-1,-2,2),'cos'),((1,0,0),(0,0,2),'sin'),((1,1,0),(-2,2,-1),'sin'),((1,1,1),(2,-2,0),'cos')]:
            f=(np.cos if kind=='cos' else np.sin)(kk[0]*X+kk[1]*Y+kk[2]*Z);u+=sgn*np.array(amp)[:,None,None,None]*f
        u*=np.sqrt(.125/em(proj(fft(u))).sum())
    elif case in ('tubes','parallel','opposite','orthogonal'):
        u=np.zeros((3,N,N,N)); sig=.42; grid=(X,Y,Z)
        for axis,sgn,c1,c2 in {'tubes':[(0,1,1.1,1.8),(0,-1,3.6,4.3),(1,1,1.8,2.2),(1,-1,4.,4.7),(2,1,2.,1.3),(2,-1,4.6,3.9)],'parallel':[(2,1,2.5,3.1),(2,1,3.8,3.1)],'opposite':[(2,1,2.5,3.1),(2,-1,3.8,3.1)],'orthogonal':[(2,1,2.5,3.1),(0,1,3.5,3.1)]}[case]:
            j,l=[i for i in range(3) if i!=axis];g=np.broadcast_to(np.exp((np.cos(grid[j]-c1)+np.cos(grid[l]-c2)-2)/sig**2),(N,N,N)).copy();g-=g.mean();u[axis]+=sgn*g
        a=proj(curl(fft(u))/safe);a*=np.sqrt(.125/em(a).sum());u=ifft(a)
    else:raise ValueError(case)
    a=proj(fft(u)); initial=em(a); E0=initial.sum(); EH0=np.array([initial[b].sum() for b in bands]);ledger=np.zeros(10+2*M); peak_flux=np.zeros(M); Z0=(k2*initial).sum();tail0=alltail(initial)
    def metrics(a,L,t):
        u=ifft(a);o=ifft(curl(a));A=np.stack([ifft(1j*k[j]*a) for j in range(3)],axis=1);S=(A+A.swapaxes(0,1))/2
        sn=np.einsum('ijxyz,jxyz->ixyz',S,o);om2=(o*o).sum(0); P=np.mean(np.sum(o*sn,axis=0))
        source=-np.einsum('ijxyz,jixyz->xyz',A,A); ph=-fft(source)*mask/safe;ph[0,0,0]=0
        H=np.stack([np.stack([ifft(-k[i]*k[j]*ph) for j in range(3)]) for i in range(3)])
        pw=-np.einsum('ixyz,ijxyz,jxyz->xyz',o,H,o)/np.maximum(om2,1e-30);top=om2>=np.quantile(om2,.99)
        e=em(a);n=proj(fft(cross(u,o))); tr=np.real(np.sum(a.conj()*n,axis=0))*w; D=2*nu*(k2*k2*e).sum();EH=np.array([e[b].sum() for b in bands]); E=e.sum(); Z=(k2*e).sum()
        W=np.sqrt(om2); xi=o/np.maximum(W,1e-15); alpha=np.sum(xi*sn,axis=0)/np.maximum(W,1e-15)
        qgeo=np.zeros_like(W); gradW=np.zeros_like(W)
        for j in range(3):
            do=ifft(1j*k[j]*curl(a)); dw=np.sum(xi*do,axis=0); qgeo+=np.sum((do-xi*dw)**2,axis=0)/np.maximum(om2,1e-30); gradW+=dw**2
        diff=nu*(np.sum(xi*ifft(-k2*curl(a)),axis=0)/np.maximum(W,1e-15)+qgeo)
        ix=np.unravel_index(W.argmax(),W.shape)
        np.savez_compressed(Path(__file__).with_name(f"{case}_{N}_t{t:.2f}.npz"),W=W.astype(np.float32)) if abs(t-round(t))<1e-8 else None
        return dict(alpha_maxpoint=float(alpha[ix]),geo_maxpoint=float(nu*qgeo[ix]),diff_maxpoint=float(diff[ix]),alpha_top=float(alpha[top].mean()),geo_top=float(nu*qgeo[top].mean()),diff_top=float(diff[top].mean()),t=t,E=float(E),Z=float(Z),P=float(P),D=float(D),omega_max=float(np.sqrt(om2.max())),top_pressure=float(pw[top].mean()),B=float(np.mean(np.sum(sn*sn,axis=0))/2),heat=float(L[0]),flux=[float(tr[b].sum()) for b in bands],EH=EH.tolist(),flux_integral=L[1:4].tolist(),high_heat=L[4:7].tolist(),positive_flux=L[7:10].tolist(),Z_bound=float(Z0+peak_flux.sum()),flux_envelope=float(peak_flux.sum()),all_cutoff_error=float(np.max(abs(alltail(e)-tail0-L[10:10+M]+L[10+M:]))),layer_cake_error=float(abs(alltail(e).sum()-Z)),all_cutoffs=M,energy_error=float(abs(E+L[0]-E0)),band_error=float(np.max(abs(EH-EH0-L[1:4]+L[4:7]))),transfer_error=float(abs(tr.sum())),stretch_error=float(abs(P-(k2*tr).sum())),edge_fraction=float(e[np.max(abs(k),axis=0)>=N/3-2].sum()/E))
    nsteps=round(T/dt);dt=T/nsteps;stride=max(1,round(.2/dt));rows=[metrics(a,ledger,0.)]
    for i in range(1,nsteps+1):
        b,p=rhs(a);c,q=rhs(a+dt*b/2);d,r=rhs(a+dt*c/2);e,s=rhs(a+dt*d);a=proj(a+dt*(b+2*c+2*d+e)/6);ledger+=dt*(p+2*q+2*r+s)/6; peak_flux=np.maximum(peak_flux,ledger[10:10+M])
        if i%stride==0 or i==nsteps:rows.append(metrics(a,ledger,i*dt))
    return dict(case=case,N=N,dt=dt,nu=nu,cuts=cuts.tolist(),rows=rows)
if __name__=='__main__' and len(sys.argv)>1:
    N=int(sys.argv[1]);case=sys.argv[2];dt=float(sys.argv[3]);T=float(sys.argv[4]);start=time.time();r=run(N,case,dt,T);Path(__file__).with_name(f'{case}_{N}.json').write_text(json.dumps(r,indent=2));print(case,N,'seconds',time.time()-start,flush=True)

# Fixed research-replay entrypoint: finite-resolution results, not certificates.
if __name__=='__main__' and len(sys.argv)==1:
    expected={'parallel':3.9503200480102736,'opposite':5.816288570265842,'orthogonal':7.385833521918259,'tubes':3.796650496865615}
    keys=('energy_error','all_cutoff_error','layer_cake_error','transfer_error','stretch_error')
    summaries=[]
    for case,peak in expected.items():
        result=run(32,case,.04,4.)
        rows=result['rows']
        errors={k:max(abs(r[k]) for r in rows) for k in keys}
        actual=max(r['omega_max'] for r in rows)
        assert len(rows)==21 and abs(rows[-1]['t']-4.)<1e-12
        assert all(np.isfinite(list(errors.values()))) and max(errors.values())<1e-7
        assert all(b['E']<=a['E']+1e-10 for a,b in zip(rows,rows[1:]))
        assert abs(actual-peak)<2e-5
        summaries.append(dict(case=case,N=32,dt=.04,peak=actual,errors=errors))
    refined=run(32,'orthogonal',.02,4.)
    refined_peak=max(r['omega_max'] for r in refined['rows'])
    assert abs(refined_peak-expected['orthogonal'])<2e-4
    assert max(abs(r['energy_error']) for r in refined['rows'])<1e-7
    print(json.dumps(dict(audit='PASS',scope='Finite periodic Fourier-Galerkin simulations; sampled diagnostics only',cases=summaries,refined_peak=refined_peak,global_regularity='UNKNOWN',physical_validation=False,verified_claims=[]),sort_keys=True))
