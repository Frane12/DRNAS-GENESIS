"""Near/far ball-average splitting on authenticated Fourier states; no integration."""
import argparse,csv,json,math,sys
from fractions import Fraction as F
from pathlib import Path
import numpy as np

RADII=(.25,.5,1.,2.)
def filter_s(q):
    m=np.ones_like(q)
    active=abs(q)>1e-2;x=q[active]
    m[active]=3*(np.sin(x)-x*np.cos(x))/x**3
    x=q[~active];m[~active]=1-x*x/10+x**4/280-x**6/15120
    return m

def m_bounds(q2):
    # Taylor expansion of ball average; alternating, decreasing for q²≤8.
    assert 0<=q2<=8
    ss=sum(F(3*(-1)**j,(2*j+3)*math.factorial(2*j+1))*q2**j for j in range(13))
    next_term=F(3,(29)*math.factorial(27))*q2**13
    return ss-next_term,ss

def exact(catalog,out):
    sys.path.insert(0,str(Path(__file__).parent/'engine'));import exact as X
    old=json.loads(catalog.read_text())['rows']; rows=[]
    def cross(a,b):return tuple(a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3))
    def pair_coeff(u):
        w={k:cross(k,v) for k,v in u.items()};co={}
        for k,v in u.items():
            n=X.dot(k,k)
            for l,y in w.items():
                m=tuple(-a-b for a,b in zip(k,l));z=w.get(m,X.zero)
                co[n]=co.get(n,F(0))+(X.dot(z,k)*X.dot(v,y)+X.dot(z,v)*X.dot(k,y))/2
        return co
    def interval(co,r):
        b=sum(co.values());lo=hi=F(0)
        for k,v in co.items():
            a1,a2=m_bounds(k*r*r)
            lo+=min(v*a1,v*a2);hi+=max(v*a1,v*a2)
        return b,(lo,hi),(b-hi,b-lo)
    for i,r in enumerate(old):
        if r['kind']!='FULL_NS_INITIAL_JET' or F(r['H'])<0 or F(r['residuals']['4,4'])<=0:continue
        d,amp,nu=map(F,(r['d'],r['amplitude'],r['nu']))
        u={k:X.scale(amp,v) for k,v in X.family(d).items()}
        v={k:X.scale(-1,c) for k,c in u.items()}
        a=pair_coeff(u);c=pair_coeff(v)
        assert all(c[k]==-a[k] for k in a)
        B=sum(a.values()); D=nu*X.ip(u,u,2)
        assert B==X.ip(u,X.bilinear(u,u)) and B-D==F(r['H'])
        assert X.ip(v,v,2)*nu==D
        outrows=[]
        for radius in map(F,RADII):
            b,far,near=interval(a,radius);bb,ff,nn=interval(c,radius)
            assert bb==-b and ff==(-far[1],-far[0]) and nn==(-near[1],-near[0])
            sg=lambda iv:'positive' if iv[0]>0 else 'negative' if iv[1]<0 else 'undetermined'
            outrows.append(dict(radius=str(radius),far_sign=sg(far),near_sign=sg(near),
                near_excess_sign=sg(tuple(x-D for x in near)),far=list(map(str,far)),near=list(map(str,near))))
        rows.append(dict(index=i,B=str(B),D=str(D),radii=outrows))
    assert len(rows)==13
    # Unit-shell ABC Beltrami curl u=u. At x=(0,0,0) all three
    # velocity components are +1; at (pi,pi,pi) all change sign.
    w=(1,1,1);S=((0,F(1,2),F(1,2)),(F(1,2),0,F(1,2)),(F(1,2),F(1,2),0))
    p=sum(w[i]*sum(S[i][j]*w[j] for j in range(3)) for i in range(3))
    assert p==3
    report=dict(scope='FINITE_T3_RATIONAL_JETS_AND_TAYLOR_INTERVALS_NO_NEW_SAT_SEARCH',
      rows=rows, beltrami=dict(global_B='0',origin_local_B='3',opposite_local_B='-3',
         explanation='Single curl eigenvalue: global B vanishes; split multiplies local b by scalar m or 1−m, so local signs persist.'))
    (out/'feedback-exact.json').write_text(json.dumps(report,indent=2)+'\n')
    print('FEEDBACK10 exact 13 original/reversed jet pairs × four radii; ABC ±3 local signs')

def pad(u,n):
    old=u.shape[-1]
    if n==old:return u
    assert n>old and n%2==0 and old%2==0
    z=np.zeros((3,n,n,n),complex); d=(n-old)//2
    z[:,d:d+old,d:d+old,d:d+old]=np.fft.fftshift(u,axes=(1,2,3))
    return np.fft.ifftshift(z,axes=(1,2,3))

def measure(u,n,nu):
    uh=pad(u,n); kk=np.rint(np.fft.fftfreq(n)*n)
    k=(kk[:,None,None],kk[None,:,None],kk[None,None,:])
    q2=sum(x*x for x in k); q=np.sqrt(q2)
    def ir(x):return np.fft.ifftn(x,axes=(-3,-2,-1),norm='forward').real
    def fr(x):return np.fft.fftn(x,axes=(-3,-2,-1),norm='forward')
    wh=np.array([1j*(k[i-2]*uh[i-1]-k[i-1]*uh[i-2]) for i in range(3)])
    w=ir(wh);r2=np.sum(w*w,axis=0);Z=float(np.mean(r2)/2)
    vel=ir(uh);vm=np.mean(vel,axis=(1,2,3));v=vel-vm[:,None,None,None]
    dot=np.sum(v*w,axis=0);den=np.sqrt(np.sum(v*v,axis=0)*r2);valid=den>1e-12*max(den.max(),1)
    align=np.divide(abs(dot),den,out=np.zeros_like(dot),where=valid)
    core=r2>=np.quantile(r2,.99);rest=~core
    thresholds={f'peak{pct}':r2>=(pct/100)**2*float(r2.max()) for pct in (50,70,90)}
    regions={'all':np.ones_like(core),'core':core,'rest':rest,**thresholds}
    directional=np.zeros_like(r2); mag=np.zeros_like(r2); unresolved=np.zeros_like(r2)
    ok=r2>1e-24*max(r2.max(),1.)
    for j in range(3):
        dw=ir(1j*k[j]*wh);d2=np.sum(dw*dw,axis=0)
        mg=np.divide(np.sum(w*dw,axis=0)**2,r2,out=np.zeros_like(r2),where=ok)
        mag+=mg
        directional+=np.where(ok,np.maximum(d2-mg,0),0)
        unresolved+=np.where(ok,0,d2)
    mul=[filter_s(q*R) for R in RADII]
    S=[np.zeros_like(r2) for _ in range(5)]
    # For padded n>=128 the pressure quadratic source is unaliased (b=31).
    psource=np.zeros_like(r2) if n>=128 else None
    for i in range(3):
        for j in range(i,3):
            gij=1j*k[j]*uh[i];gji=1j*k[i]*uh[j]
            sh=(gij+gji)/2
            weight=w[i]*w[j]*(2 if i!=j else 1)
            S[0]+=weight*ir(sh)
            for a,m in enumerate(mul,1):S[a]+=weight*ir(m*sh)
            if psource is not None:psource+=ir(gij)*ir(gji)*(2 if i!=j else 1)
    pcontract=None; pdev=None
    if psource is not None:
        ph=fr(psource)/np.where(q2>0,q2,1.);ph[0,0,0]=0
        pcontract=np.zeros_like(r2)
        for i in range(3):
            for j in range(i,3):pcontract+=w[i]*w[j]*(2 if i!=j else 1)*ir(k[i]*k[j]*ph)
        pdev=pcontract-r2*(psource-np.mean(psource))/3
    def stats(x,region):
        a=np.where(region,x,0.)
        return dict(signed=float(np.mean(a)),positive=float(np.mean(np.maximum(a,0))),negative=float(np.mean(np.minimum(a,0))))
    B=float(np.mean(S[0])); rows=[]
    assert abs(float(np.mean(mag+directional+unresolved))-float(np.sum(q2*np.sum(abs(wh)**2,axis=0))))<1e-8*(1+float(np.mean(mag+directional+unresolved)))
    for i,R in enumerate(RADII,1):
        nf=S[0]-S[i]
        groups={}
        for name,region in regions.items():
            vorticity=float(np.mean(np.where(region,r2,0.)))
            groups[name]=dict(volume_fraction=float(np.mean(region)),enstrophy_fraction=vorticity/(2*Z) if Z else None,B=stats(S[0],region),B_near=stats(nf,region),B_far=stats(S[i],region),
                 D_magnitude=nu*float(np.mean(np.where(region,mag,0.))),D_direction=nu*float(np.mean(np.where(region,directional,0.))),
                 D_near_zero_unresolved=nu*float(np.mean(np.where(region,unresolved,0.))),
                 frame_relative_helicity=float(np.mean(np.where(region,dot,0.))),
                 weighted_abs_alignment=float(np.mean(np.where(region,r2*align,0.)))/vorticity if vorticity else None,
                 pressure_signed=stats(pcontract,region) if pcontract is not None else None,
                 deviatoric_pressure_signed=stats(pdev,region) if pdev is not None else None)
        assert abs(groups['core']['B_near']['signed']+groups['rest']['B_near']['signed']-groups['all']['B_near']['signed'])<1e-8*(1+abs(B))
        assert abs(groups['all']['B_near']['signed']+groups['all']['B_far']['signed']-B)<1e-8*(1+abs(B))
        rows.append(dict(R=R,groups=groups,
                         annulus_from_previous_R=float(np.mean(S[i-1]-S[i])) if i>1 else None))
    return dict(n=n,Z=Z,B=B,E=float(np.mean(np.sum(vel**2,axis=0))/2),core_fraction=float(np.mean(core)),effective_vorticity_volume_fraction=float(np.mean(r2)**2/np.mean(r2*r2)) if Z else None,peak_threshold_fractions={key:float(np.mean(mask)) for key,mask in thresholds.items()},radii=rows)

def replay(fields,meta,out):
    audit=json.loads(meta.read_text()); m=audit['meta'];n=int(m['N']);nu=m['nu']
    rows=[]
    with np.load(fields,allow_pickle=False) as archive:
        assert set(archive.files)=={f"u_{a['index']}" for a in audit['rows']}
        for a in audit['rows']:
            v=archive[f"u_{a['index']}"];assert v.shape==(3,n,n,n) and np.isfinite(v).all()
            kk=np.rint(np.fft.fftfreq(n)*n)
            div=kk[:,None,None]*v[0]+kk[None,:,None]*v[1]+kk[None,None,:]*v[2]
            assert np.max(abs(div))<1e-8 and np.max(abs(v[:,0,0,0]))<1e-8
            item=dict(index=a['index'],archive_turnover_time=a['tau'],checks=[measure(v,n,nu),measure(v,128,nu)])
            assert abs(2*item['checks'][0]['Z']/m['Y0']-a['Y_ratio'])<1e-10
            rows.append(item)
            print('FEEDBACK10 checkpoint',a['index'],item['checks'][-1]['B'],[z['groups']['all']['B_near']['signed'] for z in item['checks'][-1]['radii']],flush=True)
    (out/'feedback-fields.json').write_text(json.dumps(dict(scope='ARCHIVED_PROJECTED_PERIODIC_FOUR_FOURIER_CHECKPOINTS',meta=m,rows=rows,
        warning='Two quadratures of the same fields, not independent trajectories; core is instantaneous enstrophy-density quantile, not a material volume.'),indent=2,allow_nan=False)+'\n')

def selftest():
    lo,hi=m_bounds(F(1)); assert float(lo)-1e-15<=filter_s(np.array([1.]))[0]<=float(hi)+1e-15
    a=filter_s(np.array([0.,.001,.25,1.]))
    assert a[0]==1 and np.all(np.diff(a)<0)
    print('FEEDBACK10 selftest OK')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('out','catalog','fields','meta'):p.add_argument('--'+k,type=Path)
    p.add_argument('--selftest',action='store_true'); a=p.parse_args()
    if a.selftest:selftest()
    else:
        a.out.mkdir(parents=True,exist_ok=False)
        if a.catalog:exact(a.catalog,a.out)
        else:replay(a.fields,a.meta,a.out)
