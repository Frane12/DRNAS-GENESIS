import os
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np
from scipy import fft,optimize
import argparse,json,time

def run(N,dt,T,case,nu=.02,sample=.05,peak0=5.,quad=96,evalquad=0):
    n=np.rint(fft.fftfreq(N)*N).astype(int); k=np.array(np.meshgrid(n,n,n,indexing='ij')); k2=np.sum(k*k,axis=0); inv=np.zeros_like(k2,dtype=float); inv[k2>0]=1/k2[k2>0]; K=(N-1)//3; mask=np.max(abs(k),axis=0)<=K
    def I(a): return fft.ifftn(a,axes=(-3,-2,-1),workers=2).real*N**3
    def F(a): return fft.fftn(a,axes=(-3,-2,-1),workers=2)/N**3
    def proj(a): return (a-k*(np.sum(k*a,axis=0)*inv))*mask
    ref=96; x=np.array(np.meshgrid(*([np.arange(ref)*2*np.pi/ref-np.pi]*3),indexing='ij'))
    def loc(center): return (x-np.array(center)[:,None,None,None]+np.pi)%(2*np.pi)-np.pi
    def bump(r,L):
        q=np.sum(r*r,axis=0)/L**2
        return np.exp(-q/np.maximum(1-q,1e-14))*(q<1)
    def impulse(c,width,axis):
        r=loc(c); q=np.sum((r/np.array(width)[:,None,None,None])**2,axis=0)
        return np.array(axis)[:,None,None,None]*np.exp(-q/2)*bump(r,2.95)
    if case=='pulse': V=impulse([.16,-.17,.23],[.62,.76,.83],[1.,.4,-.6])
    elif case=='linear':
        r=loc([.11,-.19,.25]); A=np.array([[-.7,-.6,.25],[.6,-.3,-.4],[.16,.5,1.]])
        ar=np.einsum('ij,jxyz->ixyz',A,r); V=-np.cross(r,ar,axis=0)/3*bump(r,2.85)
    elif case=='linear_smooth':
        r=loc([.11,-.19,.25]); A=np.array([[-.7,-.6,.25],[.6,-.3,-.4],[.16,.5,1.]])
        rs=np.sin(r); ar=np.einsum('ij,jxyz->ixyz',A,rs); V=-np.cross(rs,ar,axis=0)/3*np.exp(np.sum(np.cos(r)-1,axis=0)/.9**2)
    elif case=='irregular':
        V=impulse([-.55,.1,.24],[.65,.91,.72],[1,.2,-.4])+ .81*impulse([.44,.5,-.32],[.78,.6,.85],[-.3,1,.6])-.92*impulse([.28,-.72,.45],[.8,.67,.95],[.42,.3,1.])
    else: raise ValueError(case)
    rk1=np.rint(fft.fftfreq(ref)*ref).astype(int); rk=np.array(np.meshgrid(rk1,rk1,rk1,indexing='ij')); VH=fft.fftn(V,axes=(-3,-2,-1),workers=2)/ref**3; UH=1j*np.cross(rk,VH,axis=0); WH=1j*np.cross(rk,UH,axis=0); WH*=np.max(abs(rk),axis=0)<=31; WR=fft.ifftn(WH,axes=(-3,-2,-1),workers=2).real*ref**3; scale=peak0/np.sqrt(np.sum(WR**2,axis=0)).max(); ix=n%ref; u=proj(1j*np.cross(k,VH[:,ix[:,None,None],ix[None,:,None],ix[None,None,:]],axis=0))*scale
    def rhs(u):
        v=I(u); w=I(1j*np.cross(k,u,axis=0)); return proj(F(np.cross(v,w,axis=0)))-nu*k2*u
    PN=quad; assert PN>6*K; pn=np.rint(fft.fftfreq(PN)*PN).astype(int); pk=np.array(np.meshgrid(pn,pn,pn,indexing='ij')); pk2=np.sum(pk*pk,axis=0); pinv=np.zeros_like(pk2,dtype=float);pinv[pk2>0]=1/pk2[pk2>0]
    ox=np.where(abs(n)<=K)[0]; px=n[ox]%PN; active=mask.ravel(); kv=k.reshape(3,-1)[:,active]
    def up(a):
        r=np.zeros(a.shape[:-3]+(PN,PN,PN),complex);r[...,px[:,None,None],px[None,:,None],px[None,None,:]]=a[...,ox[:,None,None],ox[None,:,None],ox[None,None,:]];return r
    def pI(a):return fft.ifftn(a,axes=(-3,-2,-1),workers=2).real*PN**3
    def pF(a):return fft.fftn(a,axes=(-3,-2,-1),workers=2)/PN**3
    def phat(u):
        v=pI(up(u)); p=np.zeros((PN,PN,PN),complex)
        for i in range(3):
            for j in range(i,3):p-=pF(v[i]*v[j])*pk[i]*pk[j]*pinv*(1 if i==j else 2)
        return p
    qs=[4,8,16,32,64,128,256,512]
    from scipy.special import spherical_jn
    srad=np.sqrt(pk2)*np.pi/3; far=np.ones_like(srad); maskp=srad>0; far[maskp]=3*spherical_jn(1,srad[maskp])/srad[maskp]
    def diag(u,t):
        vec=lambda a:np.moveaxis(a,0,-1)
        mat=lambda a:np.moveaxis(a,(0,1),(-2,-1))
        dot=lambda a,b:np.einsum('...i,...i->...',a,b)
        mv=lambda A,b:np.einsum('...ij,...j->...i',A,b)
        grad=lambda a:mat(np.array([[pI(1j*pk[j]*a[i]) for j in range(3)] for i in range(3)]))
        sym=lambda A:(A+A.swapaxes(-1,-2))*.5
        uP=up(u); wh=1j*np.cross(k,u,axis=0); wp=up(wh); du=rhs(u); duP=up(du); dwh=1j*np.cross(k,du,axis=0); wtp=up(dwh)
        ddu=proj(F(np.cross(I(du),I(wh),axis=0)+np.cross(I(u),I(dwh),axis=0)))-nu*k2*du
        wttp=up(1j*np.cross(k,ddu,axis=0)); v=vec(pI(uP)); vt=vec(pI(duP)); w=vec(pI(wp)); wt=vec(pI(wtp)); wtt=vec(pI(wttp))
        A=grad(uP); At=grad(duP); S=sym(A); Gw=grad(wp)
        p=phat(u); pt=np.zeros_like(p)
        for i in range(3):
            for j in range(i,3):
                pt-=pF(vt[...,i]*v[...,j]+v[...,i]*vt[...,j])*pk[i]*pk[j]*pinv*(1 if i==j else 2)
        H=mat(np.array([[pI(-pk[i]*pk[j]*p) for j in range(3)] for i in range(3)]))
        Hfar=mat(np.array([[pI(-pk[i]*pk[j]*p*far) for j in range(3)] for i in range(3)]))
        force_H=-mv(H,w); force_far=-mv(Hfar,w); force_near=force_H-force_far
        del H,Hfar
        dxw=nu*vec(pI(-pk2*wp)); D=nu*sym(grad(-pk2*uP))
        r=up(du)+pF(np.moveaxis(mv(A,v),-1,0))+1j*pk*p+nu*pk2*uP
        rt=up(ddu)+pF(np.moveaxis(mv(At,v)+mv(A,vt),-1,0))+1j*pk*pt+nu*pk2*duP
        ehat=1j*np.cross(pk,r,axis=0); e=vec(pI(ehat)); et=vec(pI(1j*np.cross(pk,rt,axis=0)))
        vmat=vt+mv(A,v); wmat=wt+mv(Gw,v)
        wmat_full=mv(S,w)+dxw+e; closure1=float(np.max(abs(wmat-wmat_full)))
        force_projection=mv(sym(grad(r)),w)+mv(S,e)+et+mv(grad(ehat),v)
        force_visc_S=mv(D,w)
        force_visc_v=mv(S,dxw)
        force_visc_acc=nu*(vec(pI(-pk2*wtp))+mv(grad(-pk2*wp),v))
        wmat2_full=force_H+force_visc_S+force_visc_v+force_visc_acc+force_projection
        wmat2=wtt+2*mv(grad(wtp),v)+mv(Gw,vmat)
        for i in range(3):
            for j in range(i,3):
                wmat2+=vec(pI(-pk[i]*pk[j]*wp))*(v[...,i]*v[...,j]*(1 if i==j else 2))[...,None]
        closure2=float(np.max(abs(wmat2-wmat2_full)))
        m=dot(w,w); mmax=m.max(); invm=np.divide(1,m,out=np.zeros_like(m),where=m>1e-40)
        f=dot(w,wmat)*invm; ft=dot(w,wt)*invm
        acc=(dot(wmat,wmat)+dot(w,wmat2))*invm-2*f*f
        acct=(dot(wt,wt)+dot(w,wtt))*invm-2*ft*ft
        sources={'turning':dot(wmat,wmat)*invm-f*f,'radial_square':-f*f,
                 'pressure_near':dot(w,force_near)*invm,'pressure_far':dot(w,force_far)*invm,
                 'visc_strain':dot(w,force_visc_S)*invm,'visc_vortex':dot(w,force_visc_v)*invm,
                 'visc_acceleration':dot(w,force_visc_acc)*invm,'projection':dot(w,force_projection)*invm}
        # Optional independent higher spatial quadrature. The vector fields are
        # bandlimited to 3K; use all spectral coefficients, not point interpolation.
        if evalquad:
            assert evalquad>=PN
            def resamp(a):
                q=evalquad; ind=np.where(abs(pn)<=3*K)[0]; j=pn[ind]%q
                spec=pF(np.moveaxis(a,-1,0)); big=np.zeros((3,q,q,q),complex)
                big[:,j[:,None,None],j[None,:,None],j[None,None,:]]=spec[:,ind[:,None,None],ind[None,:,None],ind[None,None,:]]
                return vec(fft.ifftn(big,axes=(-3,-2,-1),workers=2).real*q**3)
            # Retain low-grid physical source evaluation; higher grid independently checks total terms.
            w=resamp(w); wmat=resamp(wmat); wmat2=resamp(wmat2); wt=resamp(wt); wtt=resamp(wtt)
            m=dot(w,w); mmax=m.max(); invm=np.divide(1,m,out=np.zeros_like(m),where=m>1e-40)
            f=dot(w,wmat)*invm;ft=dot(w,wt)*invm
            acc=(dot(wmat,wmat)+dot(w,wmat2))*invm-2*f*f
            acct=(dot(wt,wt)+dot(w,wtt))*invm-2*ft*ft
            sources={}
        stats=[]
        for power in qs:
            a=(m/mmax)**(power/2); sm=a.sum(); avg=lambda x:float(np.sum(a*x)/sm)
            fp=avg(f); ftp=avg(ft); var=power*avg((f-fp)**2); vart=power*avg((ft-ftp)**2)
            ma=avg(acc); ea=avg(acct); sa={name:avg(val) for name,val in sources.items()}
            stats.append(dict(p=power,lognorm=float(.5*np.log(mmax)+np.log(a.mean())/power),material_mean_rate=fp,eulerian_mean_rate=ftp,material_mean_acceleration=ma,material_variance=var,eulerian_mean_acceleration=ea,eulerian_variance=vart,
                    total_acceleration=ma+var,independent_acceleration=ea+vart,first_res=fp-ftp,second_res=ma+var-ea-vart,physical_source_res=(ma-sum(sa.values()) if sa else None),sources=sa))
        return dict(t=t,gridmax=float(np.sqrt(mmax)),closure1=closure1,closure2=closure2,stats=stats)
    out=[];steps=round(T/dt);stride=round(sample/dt)
    for j in range(steps+1):
        if ((evalquad==256 and any(abs(j*dt-x)<1e-10 for x in [0,.05,.06,.0625,.06375,.065,.0675,.07,.075,.1,.2])) or (evalquad!=256 and (j%stride==0 or j==steps or (evalquad and .045-1e-12<=j*dt<=.085+1e-12 and j%2==0)))):
            row=diag(u,j*dt);out.append(row); print(case,N,PN,j*dt,'res',row['closure2'],'variance128/512',row['stats'][-3]['material_variance'],row['stats'][-1]['material_variance'],'quad512',row['stats'][-1]['second_res'],flush=True)
        if j==steps:break
        a=rhs(u);bb=rhs(u+.5*dt*a);c=rhs(u+.5*dt*bb);d=rhs(u+dt*c);u+=dt/6*(a+2*bb+2*c+d)
    return dict(case=case,N=N,PN=PN,evalquad=evalquad,K=K,nu=nu,dt=dt,T=T,rows=out)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--N',type=int);p.add_argument('--quad',type=int,default=96);p.add_argument('--evalquad',type=int,default=0);p.add_argument('--dt',type=float);p.add_argument('--T',type=float,default=.2);p.add_argument('--case',default='irregular');p.add_argument('--out');p.add_argument('--sample',type=float,default=.01);a=p.parse_args();json.dump(run(a.N,a.dt,a.T,a.case,sample=a.sample,quad=a.quad,evalquad=a.evalquad),open(a.out,'w'),indent=2)
