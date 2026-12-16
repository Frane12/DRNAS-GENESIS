"""Clipped convex-vorticity diagnostics; R3 scalar checks and T3 snapshot replay.
Usage: python clipped_audit.py checkpoint96.zip checkpoint128.zip
Periodic physical volume integrals; grid maxima/derivatives are diagnostics only.
"""
import numpy as np, scipy.fft as ft, hashlib, zipfile, io, json, sys, itertools
from pathlib import Path
from fractions import Fraction as F
VOL=(2*np.pi)**3; NU=.015; CV=18/7

def algebra():
    n=0
    for a in map(F,range(1,21)):
        for s in (F(i,8) for i in range(321)):
            # Exact pointwise clipping inequality, lambda=1/2.
            assert max(F(0),s*s-a*a)<=F(4,3)*max(F(0),s-a/2)**2
            n+=1
    # Sharp scalar absorption: A=nu^2-d^2, B=2(nu+d)C.
    for nu,d,c,z in itertools.product(range(1,9),repeat=4):
        if d>nu: continue
        nu,d,c,z=map(F,(nu,d,c,z)); A=nu*nu-d*d; B=2*(nu+d)*c
        assert (nu*z+c)**2-(A*z*z+B*z)==(d*z-c)**2>=0
        n+=1
    # Gaussian g=e^{-|x|^2/2}: Newton integral at center =1/2,
    # ||g||2 ||grad g||2 / (4 pi)=sqrt(3*pi/2)/4 (radial max at center).
    gauss_cap=float(np.sqrt(3*np.pi/2)/4)
    assert gauss_cap>=.5
    return dict(exact_checks=n,gaussian_center=.5,gaussian_cap=gauss_cap)

def audit(p):
    p=Path(p); sha=hashlib.sha256(p.read_bytes()).hexdigest()
    with zipfile.ZipFile(p) as z:
        assert z.testzip() is None; raw=z.read('fourier-checkpoints.npz')
    npzsha=hashlib.sha256(raw).hexdigest(); data=np.load(io.BytesIO(raw)); out=[]
    for name in data.files:
        U=data[name]; n=U.shape[1]; k=ft.fftfreq(n,1/n); ks=[k[:,None,None],k[None,:,None],k[None,None,:]]; k2=sum(x*x for x in ks)
        inv=lambda a:ft.ifftn(a,axes=(-3,-2,-1),workers=2).real*n**3
        fft=lambda a:ft.fftn(a,axes=(-3,-2,-1),workers=2)/n**3
        U2=np.sum(abs(U)**2,axis=0); Y=VOL*float((k2*U2).sum()); E=VOL*float(U2.sum())/2
        u=inv(U)
        O=np.array([1j*(ks[1]*U[2]-ks[2]*U[1]),1j*(ks[2]*U[0]-ks[0]*U[2]),1j*(ks[0]*U[1]-ks[1]*U[0])]); omega=inv(O)
        a2=np.sum(omega**2,axis=0); a=np.sqrt(a2); xi=np.divide(omega,a,out=np.zeros_like(omega),where=a>0)
        a4=a2*a2; Q2=VOL*float(a4.mean()); da2=np.zeros_like(a); dnorm=np.zeros_like(a); along=np.zeros_like(omega)
        for j in range(3):
            dO=inv(1j*ks[j]*O); da2+=np.sum(omega*dO,axis=0)**2; dnorm+=np.sum(dO*dO,axis=0); along+=omega[j]*dO
        bpar=np.sum(xi*along,axis=0); perp=along-xi*bpar
        D4=VOL*float(np.mean(a2*dnorm+2*da2)); D_a=VOL*float(da2.mean()); Db=VOL*float(np.mean(np.sum(perp*perp,axis=0)+3.5*bpar*bpar)); alpha=3*D_a/D4 if D4 else 0.
        rows=[]
        for M in (8,16,32):
            mask=k2>=M*M; w=inv(U*mask); wpar=np.sum(w*xi,axis=0); V=np.sum(w*w,axis=0)+(CV-1)*wpar*wpar
            dprod=np.zeros_like(a)
            for j in range(3):
                dw=inv(1j*ks[j]*U*mask); dprod+=omega[j]*np.sum(omega*dw,axis=0)
            Ah=VOL*float(np.mean(a2*dprod)); Ab=-VOL*float(np.mean(a2*(np.sum(w*perp,axis=0)+3*wpar*bpar)))
            U4=VOL*float(np.mean(V*a4)); theta=(max(Ah,0)**2/(U4*D4)) if U4*D4>0 else 0.
            w2=np.sum(w*w,axis=0); e=float(w2.mean()); q=[]
            for fac in (1,4):
                b=CV*fac*e; Vb=np.maximum(V-b,0); g=np.maximum(np.sqrt(w2)-.5*np.sqrt(b/CV),0)
                clipmargin=float(np.min((4*CV/3)*g*g-Vb)); tail=VOL*float(np.mean(Vb*a4));
                R=.5; h=inv(fft(Vb)/(k2+R**-2)); kr=float(h.max()); screen_cap=kr*(4*D_a+R**-2*Q2)
                q.append(dict(fac=fac,b=b,clip_margin=clipmargin,tail=tail,tail_fraction=tail/U4 if U4 else 0.,screened_k_grid=kr,screened_form_margin=screen_cap-tail,screened_gate=(4/3)*alpha*theta*kr/NU**2))
            rows.append(dict(M=M,Ah=Ah,Ab=Ab,U4=U4,theta=theta,D4=D4,Db=Db,alpha=alpha,Q2=Q2,gate_geometry_margin=U4*Db-Ah**2,clipping=q))
        # New disjoint cuts aligned with the clipping split; direct full advective donor ledger.
        masks=[k2<64,(k2>=64)&(k2<256),(k2>=256)&(k2<1024),k2>=1024]; T=np.zeros((4,4)); J=np.zeros(k2.shape); modalE=[]; modalD=[]
        for j,mask in enumerate(masks):
            adv=np.zeros_like(u)
            for d in range(3): adv+=u[d]*inv(1j*ks[d]*U*mask)
            advh=fft(adv); work=-VOL*np.sum(np.real(np.conj(U)*advh),axis=0); J+=work
            for i,mi in enumerate(masks): T[i,j]=float(work[mi].sum())
            modalE.append(float(VOL*U2[mask].sum()/2));modalD.append(float(VOL*NU*(k2*U2)[mask].sum()))
        raw=[]
        for K in (8,16,32):
            Bm=k2>=K*K/4; W=np.clip((k2/K**2-1)/3,0,1); V=W-Bm/16
            B=VOL*float(U2[Bm].sum())/2; Fw=VOL*float((W*U2).sum())/2; Z=Fw-B/16; JB=float(J[Bm].sum()); JF=float((J*W).sum()); DB=VOL*float((k2*U2)[Bm].sum()); DF=VOL*float((W*k2*U2).sum()); P=JF-JB/16-NU*(DF-DB/16)+(31/32)*NU*K*K*Z
            raw.append(dict(K=K,B=B,F=Fw,q=Fw/B if B>0 else None,Z=Z,P=P,JB=JB,JF=JF,DB=DB,DF=DF))
        out.append(dict(n=n,name=name,E=E,Y=Y,rows=rows,T=T.tolist(),modal_energy=modalE,modal_dissipation=modalD,raw=raw,antisym=float(np.max(abs(T+T.T))),net=float(J.sum())))
        print(n,name,'done',flush=True)
    return dict(sha256=sha,npz_sha256=npzsha,rows=out)

if __name__=='__main__':
    out=dict(scope='R3 scalar/analytic Gaussian checks; T3 original-grid snapshot physical integrals; no time certificate; screened periodic diagnostic only',algebra=algebra(),archives=[audit(p) for p in sys.argv[1:]])
    Path(__file__).with_name('clipped_results.json').write_text(json.dumps(out,indent=2)+'\n')
    allrows=[r for a in out['archives'] for r in a['rows']]; rs=[r for x in allrows for r in x['rows']]; qs=[q for r in rs for q in r['clipping']]
    print('algebra',out['algebra'],'max_bend_rel',max(abs(r['Ah']-r['Ab'])/max(1,abs(r['Ah'])) for r in rs),'max_antisym',max(r['antisym'] for r in allrows),'max_net',max(abs(r['net']) for r in allrows),'min_clip_margin',min(q['clip_margin'] for q in qs),'min_form_margin',min(q['screened_form_margin'] for q in qs))
    for a in out['archives']:
        r=a['rows'][-1]; print(r['n'],r['name'],'theta',[v['theta'] for v in r['rows']],'tail fractions',[[q['tail_fraction'] for q in v['clipping']] for v in r['rows']],'RAW q',[v['q'] for v in r['raw']],'P',[v['P'] for v in r['raw']])
