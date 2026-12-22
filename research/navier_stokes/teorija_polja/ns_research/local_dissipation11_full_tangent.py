import argparse,csv,json,hashlib
from pathlib import Path
import numpy as np
from local_nonlocal_feedback10 import filter_s,pad
from scipy.fft import fftn,ifftn
def measure(u,n,nu):
    uh=pad(u,n); k1=np.rint(np.fft.fftfreq(n)*n)
    k=[k1[:,None,None],k1[None,:,None],k1[None,None,:]]
    q2=sum(x*x for x in k); q=np.sqrt(q2)
    def ir(x):return ifftn(x,axes=(-3,-2,-1),norm='forward',workers=2).real
    def fr(x):return fftn(x,axes=(-3,-2,-1),norm='forward',workers=2)
    def curl(x):return np.array([1j*(k[i-2]*x[i-1]-k[i-1]*x[i-2]) for i in range(3)])
    wh=curl(uh); w=ir(wh); v=ir(uh)
    gg=np.array([[ir(1j*k[j]*uh[i]) for j in range(3)] for i in range(3)])
    adv=np.array([fr(-sum(v[j]*gg[i,j] for j in range(3))) for i in range(3)])
    lamb=sum(k[i]*adv[i] for i in range(3))/np.where(q2>0,q2,1)
    pressure=-np.array([ki*lamb for ki in k]); rhs=adv+pressure-nu*q2*uh
    psource=fr(sum(gg[i,j]*gg[j,i] for i in range(3) for j in range(3)))
    assert np.max(abs(psource+1j*q2*lamb))<1e-8*(1+np.max(abs(psource)))
    wth=curl(rhs); wt=ir(wth)
    stretch=np.einsum('ijxyz,jxyz->ixyz',gg,w)
    dw_vis=ir(-nu*q2*wh)
    Z=float(np.mean(np.sum(w*w,axis=0))/2); P=float(np.sum(q2*np.sum(abs(wh)**2,axis=0)))
    Pprime=float(2*np.real(np.sum(q2*np.sum(wh.conj()*wth,axis=0))))
    Pprime_x=float(2*sum(np.mean(np.sum(ir(1j*kj*wh)*ir(1j*kj*wth),axis=0)) for kj in k))
    Pprime_nonlinear=float(2*np.real(np.sum(q2*np.sum(wh.conj()*curl(adv),axis=0))))
    assert abs(Pprime_x-Pprime)<1e-8*(1+abs(Pprime))
    recovery=float(2*nu**2*np.sum(q2*q2*np.sum(abs(wh)**2,axis=0)))
    assert abs(Pprime-Pprime_nonlinear+recovery/nu)<1e-8*(1+abs(Pprime)+abs(Pprime_nonlinear)+recovery/nu)
    out=[]
    for R in (.25,.5):
        m=1-filter_s(q*R); B=Bp=Ca=Cs=Cp=Cv=0.
        for i in range(3):
            for j in range(i,3):
                fac=2 if i!=j else 1
                def strain(y):return .5j*(k[j]*y[i]+k[i]*y[j])
                sh=m*strain(uh); S=ir(sh); ww=fac*w[i]*w[j]
                B+=np.mean(ww*S)
                Bp+=np.mean(fac*(wt[i]*w[j]+w[i]*wt[j])*S+ww*ir(m*strain(rhs)))
                geom=-.5*sum(gg[i,h]*gg[h,j]+gg[j,h]*gg[h,i] for h in range(3))
                geomh=m*fr(geom)
                Ca+=np.mean(ww*(ir(m*strain(adv)-geomh)+sum(v[h]*ir(1j*k[h]*sh) for h in range(3))))
                Cs+=np.mean(ww*ir(geomh)+fac*(stretch[i]*w[j]+w[i]*stretch[j])*S)
                Cp+=np.mean(ww*ir(m*strain(pressure)))
                Cv+=np.mean(ww*ir(-nu*q2*sh)+fac*(dw_vis[i]*w[j]+w[i]*dw_vis[j])*S)
        defect=float(Bp-Ca-Cs-Cp-Cv)
        assert abs(defect)<1e-8*(1+sum(abs(x) for x in (Ca,Cs,Cp,Cv))),defect
        H=float(B-nu*P); Hp=float(Bp-nu*Pprime)
        out.append(dict(R=R,Z=Z,Bnear=float(B),Bnear_prime=float(Bp),P=P,Pprime=Pprime,Pprime_x=Pprime_x,Pprime_nonlinear=Pprime_nonlinear,Hnear=H,Hnear_prime=Hp,G_near_active=Hp/Z**3 if H>0 and Z>0 else 0.,recovery=recovery,advection_commutator=float(Ca),stretch=float(Cs),pressure=float(Cp),diffusion=float(Cv),derivative_residual=defect))
    return out
if __name__=='__main__':
    nu=.125;n=8;u=np.zeros((3,n,n,n),complex);u[1,1,0,0]=u[1,-1,0,0]=.5
    for z in measure(u,n,nu):
        assert np.isclose(z['P'],.5) and np.isclose(z['Pprime'],-nu)
        assert np.isclose(z['Hnear_prime'],nu**2) and np.isclose(z['recovery'],nu**2)
        assert all(abs(z[key])<1e-14 for key in ('Bnear','Bnear_prime','advection_commutator','stretch','pressure','diffusion'))
    p=argparse.ArgumentParser(); p.add_argument('--fields'); p.add_argument('--meta'); p.add_argument('--out',default='instantaneous-results.json'); p.add_argument('--grid',type=int,default=128); args=p.parse_args()
    if args.fields and args.meta:
        hashes={}
        for path, digest in [(args.fields,"a44e16547e3a86e34878cc180cf9fc264c1d11c910420dbfe36642a8f06aa6ab"),(args.meta,"a71f6b11fc5a23eadbb791ffd93096b6b9e2232b876201012aa50757b9acaa0a")]:
            with open(path,"rb") as f: actual=hashlib.file_digest(f,"sha256").hexdigest()
            assert actual==digest,(path,actual); hashes[path]=actual
        meta=json.load(open(args.meta));m=meta['meta'];rows=[]
        with np.load(args.fields,allow_pickle=False) as a:
            for row in meta['rows']:
                index=row['index']; u=a[f'u_{index}']; cut=int(m['b'])
                kk=np.rint(np.fft.fftfreq(u.shape[-1])*u.shape[-1]);
                for axis in (1,2,3): assert np.max(np.abs(np.take(u,np.flatnonzero(abs(kk)>cut),axis=axis)))<1e-12
                assert args.grid>4*cut
                out=measure(u,args.grid,m['nu'])
                assert abs(2*out[0]['Z']/m['Y0']-row['Y_ratio'])<1e-10
                rows.append(dict(index=index,tau_archive=row['tau'],checks=out))
                print(index,[(v['Hnear'],v['Hnear_prime']) for v in out],flush=True)
        json.dump(dict(method='full untruncated NS derivative evaluated at frozen Galerkin finite Fourier states; instantaneous only',quadrature=args.grid,source_sha256=hashes,retained_K=cut,meta=m,rows=rows),open(args.out,'w'),indent=2)
        flat=[dict(index=row['index'],tau_archive=row['tau_archive'],**values) for row in rows for values in row['checks']]
        with Path(args.out).with_suffix('.csv').open('w',newline='') as stream:
            writer=csv.DictWriter(stream,fieldnames=list(flat[0]));writer.writeheader();writer.writerows(flat)
