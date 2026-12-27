"""Large-field full retained spherical Fourier states: instantaneous continuum PDE tangent.
No additional diagnostic cutoff. Two diagonal phases integrate all degree <=5
polynomials exactly in Fourier algebra when n>4K and 5K<sqrt(2)n.
Memory-mapped fields and slab contractions; floating-point numerical audit.
"""
from pathlib import Path
import argparse, json, tempfile, gc, hashlib
import numpy as np
from scipy import fft
PAIRS=[(i,j) for i in range(3) for j in range(i,3)]
# Fixed raw units, not an asserted universal threshold. Clipping is non-polynomial.
TAIL_LEVELS=(100.,1000.,10000.,100000.)
MAC_TAIL_LEVELS=(.1,.5,1.,2.,4.,8.)+TAIL_LEVELS
def tail_tag(threshold):return 'gram_excess_'+format(threshold,'g').replace('.','p')+'_'
AX=(-3,-2,-1)
def ks(n):
    f=fft.fftfreq(n,1/n).round();r=fft.rfftfreq(n,1/n).round()
    return f[:,None,None],f[None,:,None],r[None,None,:]
def spec_inner(a,b,n,fac=1):
    w=np.ones(n//2+1);w[1:-1]=2
    return float(np.sum(w[None,None,:]*fac*(a.conj()*b).real,dtype=np.float64))
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for x in iter(lambda:f.read(2**20),b''): h.update(x)
    return h.hexdigest()
def tr(x):return np.trace(x,axis1=-2,axis2=-1)
def tp(x):return x.swapaxes(-1,-2)
def inner(a,b):return np.sum(a*b,axis=(-1,-2))
def anti(a,b):return a@b+b@a
def comm(a,b):return a@b-b@a
def tf(x):return x-tr(x)[...,None,None]*np.eye(3)/3
def omega(g):return np.stack([g[...,2,1]-g[...,1,2],g[...,0,2]-g[...,2,0],g[...,1,0]-g[...,0,1]],axis=-1)
def dot(a,b):return np.sum(a*b,axis=-1)
def field(path,rectangular=False):
    with np.load(path) as a:
        m=int(a['n']);cut=int(a['cut']);nu=float(a['nu']);t=float(a['t']);old=(a['half'] if 'half' in a else a['u'][:,:,:,:m//2+1])
    k0=ks(m);q0=sum(x*x for x in k0)
    if rectangular:
        axis=m//2-1 if m%2==0 else m//2
        mask=np.broadcast_to((np.abs(k0[0])<=axis)&(np.abs(k0[1])<=axis)&(np.abs(k0[2])<=axis),q0.shape)
        assert not np.any(~mask) or np.max(np.abs(old[:,~mask]))<1e-14, 'nonzero native Nyquist; cannot use rectangular guard'
        n=fft.next_fast_len(5*axis+1);n+=n%2;assert n>5*axis
    else:
        axis=cut;mask=q0<=cut*cut
        assert np.max(np.abs(old[:,~mask]))<1e-14, 'nonzero outside declared spherical support'
        n=fft.next_fast_len(4*cut+2);n+=n%2;assert n>4*cut and 5*cut<2**.5*n
    k=ks(n);q=sum(x*x for x in k);iq=np.divide(1,q,out=np.zeros_like(q),where=q>0)
    U=np.zeros((3,n,n,n//2+1),complex)
    if n>=m:
        ix=fft.fftfreq(m,1/m).round().astype(int)%n
        U[np.ix_(np.arange(3),ix,ix,np.arange(m//2+1))]=old
    else:
        ix=fft.fftfreq(n,1/n).round().astype(int)%m;z=np.minimum(np.arange(n//2+1),m//2)
        U=np.stack([u[np.ix_(ix,ix,z)] for u in old])
        U*=q<=cut**2 if not rectangular else np.broadcast_to((np.abs(k[0])<=axis)&(np.abs(k[1])<=axis)&(np.abs(k[2])<=axis),q.shape)
    del old
    div=sum(kj*uj for kj,uj in zip(k,U))
    divmax=float(np.max(abs(div)))
    removed=spec_inner(div,div,n,iq);orig=sum(spec_inner(u,u,n) for u in U)
    projection_rel=(max(0.,removed)/max(1e-300,orig))**.5;div*=iq
    for i in range(3):U[i]-=k[i]*div
    del div
    return U,k,q,iq,n,m,cut,nu,t,divmax,projection_rel,axis
def phase(U,k,q,iq,n,nu,shift,work,strain_centroid=False):
    # Same exact phase shifts, but write large spectra and derivative triplets to disk.
    def mmap(name,shape,dtype='d'):return np.memmap(Path(work)/name,mode='w+',dtype=dtype,shape=shape)
    if shift:
        shifted=mmap('Ushift',U.shape,'D');factor=np.exp(1j*shift*sum(k))
        for i in range(3):np.multiply(U[i],factor,out=shifted[i])
        shifted.flush();del factor;U=shifted
    iv=lambda x:fft.irfftn(x,s=(n,n,n),axes=AX,norm='forward',workers=2)
    fw=lambda x:fft.rfftn(x,axes=AX,norm='forward',workers=2)
    G=mmap('G',(3,3,n,n,n)); V=mmap('V',(3,3,n,n,n)); B=mmap('B',(6,n,n,n)); Test=mmap('Test',(6,n,n,n));TestA=mmap('TestA',(6,n,n,n)) if strain_centroid else None; vel=mmap('u',(3,n,n,n))
    for i in range(3):
        vel[i]=iv(U[i])
        for j in range(3):G[i,j]=iv(1j*k[j]*U[i])
    G.flush();vel.flush()
    slabs=[slice(i,min(i+4,n)) for i in range(0,n,4)]
    get=lambda arr,sl:np.asarray(arr[:,:,sl]).transpose(2,3,4,0,1)
    def getB(sl,arr=B):
        b=np.empty((sl.stop-sl.start,n,n,3,3))
        for l,(i,j) in enumerate(PAIRS):b[...,i,j]=b[...,j,i]=arr[l,sl]
        return b
    Q=mmap('Q',(n,n,n));NL=mmap('NL',U.shape,'D');vwork=mmap('vwork',Q.shape)
    dwork=mmap('dwork',(3,n,n,n))
    for sl in slabs:
        g=get(G,sl);Q[sl]=tr(g@g)
    Qh=mmap('Qh',q.shape,'D');Qh[:]=fw(Q);Qh[0,0,0]=0;Qh.flush();del Q
    ph=mmap('ph',q.shape,'D');np.multiply(Qh,iq,out=ph);ph.flush()
    # actual full quadratic velocity tangent, no native Galerkin cutoff
    for i in range(3):
        j=(i+1)%3;l=(i+2)%3
        for sl in slabs:
            om=omega(get(G,sl));vwork[sl]=vel[j,sl]*om[...,l]-vel[l,sl]*om[...,j]
        NL[i]=fw(vwork)
    div=sum(kj*uj for kj,uj in zip(k,NL))*iq
    for i in range(3):NL[i]-=k[i]*div
    del div
    for i in range(3):NL[i]-=nu*q*U[i]
    NL.flush();W=NL
    D=nu*sum(spec_inner(x,x,n,q*q) for x in U)
    Z=sum(spec_inner(x,x,n,q) for x in U)
    E=.5*sum(spec_inner(x,x,n) for x in U)
    Dprime=2*nu*sum(spec_inner(x,y,n,q*q) for x,y in zip(U,W))
    # Store direct tangent before allocating other large working fields.
    for i in range(3):
        for j in range(3):V[i,j]=iv(1j*k[j]*W[i])
    V.flush();del W,NL;gc.collect()
    # B0 = K0+(S^2)^0, Tstar=mathcal T^*B; all full quadratic modes.
    Ts=mmap('Ts',q.shape,'D');Ts[:]=0;F0=gradB=gradCrossK=lapB2=lapCrossK=gradient_transport=F_A=G_A=lapA2=gradient_transport_A=0.
    for l,(i,j) in enumerate(PAIRS):
        kh=-k[i]*k[j]*ph+(Qh/3 if i==j else 0)
        real=iv(kh);mult=1 if i==j else 2
        for sl in slabs:
            g=get(G,sl);s=(g+tp(g))/2
            ss=s@s;vwork[sl]=ss[...,i,j]-(tr(ss)/3 if i==j else 0)+real[sl]
        B[l]=vwork;bh=fw(vwork)
        F0+=.5*mult*spec_inner(bh,bh,n);gradB+=mult*spec_inner(bh,bh,n,q)
        gradCrossK+=mult*spec_inner(bh,kh,n,q)
        lapB2+=mult*spec_inner(bh,bh,n,q*q);lapCrossK+=mult*spec_inner(bh,kh,n,q*q)
        Test[l]=iv(q*bh)
        for j0,kl in enumerate(k):dwork[j0]=iv(1j*kl*bh)
        dwork.flush();dB=dwork
        for sl in slabs:
            gg=get(G,sl);ss=(gg+tp(gg))/2
            db=np.stack([x[sl] for x in dB],axis=-1)
            gradient_transport-=mult*float(np.sum(dot(db,(ss@db[...,None])[...,0]),dtype='d'))/n**3
        del dB
        if strain_centroid:
            ah=bh-kh;TestA[l]=iv(q*ah);F_A+=.5*mult*spec_inner(ah,ah,n);G_A+=mult*spec_inner(ah,ah,n,q);lapA2+=mult*spec_inner(ah,ah,n,q*q)
            for j0,kl in enumerate(k):dwork[j0]=iv(1j*kl*ah)
            dwork.flush();dA=dwork
            for sl in slabs:
                gg=get(G,sl);ss=(gg+tp(gg))/2
                da=np.stack([x[sl] for x in dA],axis=-1)
                gradient_transport_A-=mult*float(np.sum(dot(da,(ss@da[...,None])[...,0]),dtype='d'))/n**3
            del dA,ah
        Ts+=mult*(-k[i]*k[j]*iq+(1/3 if i==j else 0))*bh
        Ts.flush();B.flush();Test.flush()
        if strain_centroid:TestA.flush()
        del real,bh,kh
    B.flush();Test.flush()
    if strain_centroid:TestA.flush()
    Ts[0,0,0]=0
    ts=mmap('ts',(n,n,n));ts[:]=iv(Ts);ts.flush()
    ts_test=mmap('ts_test',(n,n,n));ts_test[:]=iv(q*Ts);ts_test.flush();del Ts
    # All Eulerian tangent components are already on disk; reused for Laplacian.
    out={}; N=float(n**3)
    def add(key,x):out[key]=out.get(key,0.)+float(np.sum(x,dtype='d'))/N
    def fields(sl):
        g=get(G,sl);s=(g+tp(g))/2;o=(g-tp(g))/2;b=getB(sl);ss=s@s;qt=tr(g@g)
        K=b-tf(ss)-qt[...,None,None]*np.eye(3)/3
        return g,s,o,b,ss,K
    for sl in slabs:
        g,s,o,b,ss,K=fields(sl);v=get(V,sl);sv=(v+tp(v))/2;om=omega(g);ot=omega(v);so=(s@om[...,None])[...,0]
        A=g@tp(g);C=tp(g)@g;R=tf(A+C)/4;Rtest=(R@g+g@R)/2
        add('P',dot(om,so));add('Pprime_stretch',dot(so,so));add('Pprime_pressure',-dot(om,(K@om[...,None])[...,0]))
        add('Pprime_direct',2*dot(ot,so)+dot(om,(sv@om[...,None])[...,0]))
        add('gram_anisotropic_norm2',inner(R,R))
        gd=-inner(R,anti(s,A+C))/4;gr=inner(R,-comm(o,A)+comm(o,C))/4
        gp=-inner(Rtest,K);gt=inner(Rtest,v)
        add('gram_normprime_half_deformation',gd)
        add('gram_normprime_half_rotation',gr)
        add('gram_normprime_half_pressure',gp)
        add('gram_normprime_half_direct',gt)
        rn=np.sqrt(inner(R,R))
        out['gram_raw_max']=max(out.get('gram_raw_max',0.),float(np.max(rn)))
        for threshold in (MAC_TAIL_LEVELS if strain_centroid else TAIL_LEVELS):
            tag=tail_tag(threshold)
            scale=np.divide(threshold,rn,out=np.ones_like(rn),where=rn>0)
            scale=np.maximum(0.,1-scale)
            add(tag+'volume',rn>threshold)
            add(tag+'storage',.5*np.maximum(0.,rn-threshold)**2)
            for name,val in [('deformation',gd),('rotation',gr),('pressure',gp),('direct',gt)]:
                add(tag+name,scale*val)
        add('F0prime_direct',2*ts[sl]*tr(g@v)+inner(b,anti(s,sv)))
        tb=getB(sl,Test);tt=ts_test[sl]
        add('gradient_half_dot_direct',2*tt*tr(g@v)+inner(tb,anti(s,sv)))
        add('grad_nl_pressure_cubic',-2*tt*tr(g@g@g))
        add('grad_nl_pressure_joint',-2*tt*inner(s,K)-inner(tb,anti(s,K)))
        add('grad_nl_deformation',-inner(tb,anti(s,ss)))
        add('grad_nl_rotation',-inner(tb,anti(s,o@o)))
        if strain_centroid:
            aa=tf(ss);ta=getB(sl,TestA)
            for tag,test in [('A_',aa),('A_grad_',ta)]:
                add(tag+'direct',inner(test,anti(s,sv)))
                add(tag+'deformation',-inner(test,anti(s,ss)))
                add(tag+'rotation',-inner(test,anti(s,o@o)))
                add(tag+'pressure',-inner(test,anti(s,K)))
        add('nl_pressure_cubic',-2*ts[sl]*tr(g@g@g))
        add('nl_pressure_joint',-2*ts[sl]*inner(s,K)-inner(b,anti(s,K)))
        add('nl_deformation',-inner(b,anti(s,ss)))
        add('nl_rotation',-inner(b,anti(s,o@o)))
        add('gram_misalignment',inner(A-C,A-C));add('gram_left_deviatoric',inner(tf(A),tf(A)))
    for i in range(3):
        for j in range(3):V[i,j]=iv(-1j*q*k[j]*U[i])
    V.flush()
    for sl in slabs:
        g,s,o,b,ss,K=fields(sl);v=get(V,sl);sv=(v+tp(v))/2;om=omega(g);ol=omega(v);so=(s@om[...,None])[...,0]
        A=g@tp(g);C=tp(g)@g;R=tf(A+C)/4;Rtest=(R@g+g@R)/2
        add('Pprime_visc_curl',2*nu*dot(ol,so));add('Pprime_visc_strain',nu*dot(om,(sv@om[...,None])[...,0]))
        gv=nu*inner(Rtest,v)
        add('gram_normprime_half_viscosity',gv)
        rn=np.sqrt(inner(R,R))
        for threshold in (MAC_TAIL_LEVELS if strain_centroid else TAIL_LEVELS):
            scale=np.divide(threshold,rn,out=np.ones_like(rn),where=rn>0)
            add(tail_tag(threshold)+'viscosity',np.maximum(0.,1-scale)*gv)
        add('F0prime_visc_pressure_tangent',2*nu*ts[sl]*tr(g@v));add('F0prime_visc_strain_tangent',nu*inner(b,anti(s,sv)))
        tb=getB(sl,Test);tt=ts_test[sl]
        add('grad_visc_pressure_tangent',2*nu*tt*tr(g@v));add('grad_visc_strain_tangent',nu*inner(tb,anti(s,sv)))
        if strain_centroid:
            aa=tf(ss);ta=getB(sl,TestA)
            add('A_heat_tangent',nu*inner(aa,anti(s,sv)))
            add('A_grad_heat_tangent',nu*inner(ta,anti(s,sv)))
    # independent direct transport commutator from actual pressure and q derivatives
    for l in range(3):
        der=iv(1j*k[l]*Qh)
        for sl in slabs:
            add('transport_comm',-ts[sl]*vel[l,sl]*der[sl])
            add('grad_transport_comm',-ts_test[sl]*vel[l,sl]*der[sl])
        del der
        for h,(i,j) in enumerate(PAIRS):
            # B tracefree globally: K rather than K0 is equally valid.
            der=iv(-1j*k[i]*k[j]*k[l]*ph);mult=1 if i==j else 2
            for sl in slabs:
                add('transport_comm',mult*B[h,sl]*vel[l,sl]*der[sl])
                add('grad_transport_comm',mult*Test[h,sl]*vel[l,sl]*der[sl])
            del der
    out.update(E=E,Z=Z,D=D,Dprime=Dprime,F0=F0,gradient_B0_norm2=gradB,joint_heat=-nu*gradB,
        mixed_visc_pressure=out['F0prime_visc_pressure_tangent']+nu*gradCrossK,
        mixed_visc_strain=out['F0prime_visc_strain_tangent']+nu*(gradB-gradCrossK),
        grad_joint_heat=-nu*lapB2,grad_transport_strain=gradient_transport,
        grad_mixed_visc_pressure=out['grad_visc_pressure_tangent']+nu*lapCrossK,
        grad_mixed_visc_strain=out['grad_visc_strain_tangent']+nu*(lapB2-lapCrossK))
    if strain_centroid:
        out.update(A_F=F_A,A_G=G_A,A_heat=-nu*G_A,A_grad_heat=-nu*lapA2,
          A_mixed=out['A_heat_tangent']+nu*G_A,A_grad_mixed=out['A_grad_heat_tangent']+nu*lapA2,A_grad_transport_strain=gradient_transport_A)
    del G,V,B,Test,TestA,vel,Qh,ph,ts,ts_test,vwork,dwork;gc.collect()
    return out
def run(path,workdir=None,rectangular=False,phase_control=False,strain_centroid=False):
    U,k,q,iq,n,m,cut,nu,t,div,projection_rel,axis=field(path,rectangular)
    with tempfile.TemporaryDirectory(dir=workdir) as wd:
        mapped=np.memmap(Path(wd)/'Uinput',mode='w+',dtype='D',shape=U.shape)
        mapped[:]=U;mapped.flush();del U;U=mapped;gc.collect()
        a=phase(U,k,q,iq,n,nu,0.,wd,strain_centroid)
        two_phase=(not rectangular) or phase_control
        b=phase(U,k,q,iq,n,nu,np.pi/n,wd,strain_centroid) if two_phase else a
    d={k:(x+b[k])/2 for k,x in a.items()}
    d['Pprime_reconstructed']=sum(d[k] for k in ('Pprime_stretch','Pprime_pressure','Pprime_visc_curl','Pprime_visc_strain'))
    d['H']=d['P']-d['D'];d['Hprime']=d['Pprime_reconstructed']-d['Dprime']
    d['Pprime_residual']=d['Pprime_direct']-d['Pprime_reconstructed']
    d['gram_normprime_half_reconstructed']=sum(d[k] for k in ('gram_normprime_half_deformation','gram_normprime_half_rotation','gram_normprime_half_pressure','gram_normprime_half_viscosity'))
    d['gram_rate_residual']=d['gram_normprime_half_direct']-d['gram_normprime_half_reconstructed']
    d['F0prime_reconstructed']=sum(d[k] for k in ('nl_pressure_cubic','nl_pressure_joint','nl_deformation','nl_rotation','transport_comm','joint_heat','mixed_visc_pressure','mixed_visc_strain'))
    d['F0prime_residual']=d['F0prime_direct']-d['F0prime_reconstructed']
    gradkeys=('grad_nl_pressure_cubic','grad_nl_pressure_joint','grad_nl_deformation','grad_nl_rotation','grad_transport_comm','grad_joint_heat','grad_mixed_visc_pressure','grad_mixed_visc_strain','grad_transport_strain')
    d['gradient_half_dot_reconstructed']=sum(d[k] for k in gradkeys)
    d['gradient_tangent_residual']=d['gradient_half_dot_direct']-d['gradient_half_dot_reconstructed']
    # κ = G_B/(2F0); pair identical source groups; only gradient transport has no zero-order analogue.
    if d['F0']>0:
        kap=d['gradient_B0_norm2']/(2*d['F0']);d['centroid_kappa']=kap
        d['centroid_kappa_prime_direct']=(d['gradient_half_dot_direct']-kap*d['F0prime_direct'])/d['F0']
        for key in gradkeys:
            bkey=key[5:]
            d['centroid_'+bkey]=(d[key]-kap*d.get(bkey,0.))/d['F0']
        d['centroid_kappa_prime_reconstructed']=sum(d['centroid_'+key[5:]] for key in gradkeys)
        d['centroid_residual']=d['centroid_kappa_prime_direct']-d['centroid_kappa_prime_reconstructed']
    if strain_centroid:
        names=('deformation','rotation','pressure','heat','mixed')
        for tag,terms in [('A_',names),('A_grad_',(*names,'transport_strain'))]:
            d[tag+'reconstructed']=sum(d[tag+k] for k in terms)
            d[tag+'residual']=d[tag+'direct']-d[tag+'reconstructed']
            assert abs(d[tag+'residual'])<1e-8*max(1.,sum(abs(d[tag+k]) for k in terms)),(tag,d[tag+'residual'])
        if d['A_F']>0:
            ak=d['A_G']/(2*d['A_F']);d['A_centroid']=ak
            d['A_centroid_prime_direct']=(d['A_grad_direct']-ak*d['A_direct'])/d['A_F']
            for name in (*names,'transport_strain'):
                d['A_centroid_'+name]=(d['A_grad_'+name]-ak*d.get('A_'+name,0.))/d['A_F']
            d['A_centroid_prime_reconstructed']=sum(d['A_centroid_'+name] for name in (*names,'transport_strain'))
            d['A_centroid_residual']=d['A_centroid_prime_direct']-d['A_centroid_prime_reconstructed']
    d['gram_orientation_residual']=d['gram_anisotropic_norm2']-(d['gram_left_deviatoric']/4-d['gram_misalignment']/16)
    d['nonlinear_source']=sum(d[k] for k in ('nl_pressure_cubic','nl_pressure_joint','nl_deformation','nl_rotation','transport_comm'))
    for threshold in (MAC_TAIL_LEVELS if strain_centroid else TAIL_LEVELS):
        tag=tail_tag(threshold)
        d[tag+'material_sum']=sum(d[tag+k] for k in ('deformation','rotation','pressure','viscosity'))
        d[tag+'direct_minus_material']=d[tag+'direct']-d[tag+'material_sum']
        d[tag+'phase_delta_storage']=(a[tag+'storage']-b[tag+'storage']) if two_phase else None
        d[tag+'phase_delta_direct']=(a[tag+'direct']-b[tag+'direct']) if two_phase else None
    d['gram_raw_max_phase_delta']=a['gram_raw_max']-b['gram_raw_max'] if two_phase else None
    d['gram_raw_sample_max']=max(a['gram_raw_max'],b['gram_raw_max'])
    for key,terms in {
      'Pprime_residual':['Pprime_direct','Pprime_stretch','Pprime_pressure','Pprime_visc_curl','Pprime_visc_strain'],
      'gram_rate_residual':['gram_normprime_half_direct','gram_normprime_half_deformation','gram_normprime_half_rotation','gram_normprime_half_pressure','gram_normprime_half_viscosity'],
      'F0prime_residual':['F0prime_direct','F0prime_reconstructed','nonlinear_source','joint_heat','mixed_visc_pressure','mixed_visc_strain'],
      'gram_orientation_residual':['gram_anisotropic_norm2','gram_left_deviatoric','gram_misalignment'],
      'gradient_tangent_residual':['gradient_half_dot_direct','gradient_half_dot_reconstructed',*gradkeys],
    }.items():
        scale=max(1.,sum(abs(d[x]) for x in terms));assert abs(d[key])/scale<1e-8,(key,d[key],scale)
    d.update(t=t,nu=nu,native_n=m,native_cut=cut,padded_n=n,divmax_preprojection=div,sha256=sha(path),path=str(path),
      integration=('n>5*max-axis rectangular input; one phase exact polynomial quadrature' if rectangular else 'two diagonal phase average; full spherical input')+'; continuum instantaneous tangent',projection_relative_L2=projection_rel,axis_support_bound=axis,phase_count=2 if two_phase else 1,phase_delta_F0prime=(a['F0prime_direct']-b['F0prime_direct']) if two_phase else None)
    return d
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('path');p.add_argument('--out');p.add_argument('--workdir');p.add_argument('--rectangular',action='store_true');p.add_argument('--clip-phase-control',action='store_true');p.add_argument('--strain-centroid',action='store_true');a=p.parse_args()
    d=run(a.path,a.workdir,a.rectangular,a.clip_phase_control,a.strain_centroid)
    if a.out:Path(a.out).write_text(json.dumps(d,indent=2))
    print(json.dumps(d),flush=True)
