"""Fixed-radius signed near-dissipation derivative; no new evolution."""
import argparse,csv,json,math
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from local_nonlocal_feedback10 import filter_s, pad

def exact(out=None):
    # Positive cubic production for u=(cos y,0,cos x+sin(x+y)).
    # An exact periodic trapezoid for these trigonometric polynomials.
    c=(1,0,-1,0);s=(0,1,0,-1)
    p=F(sum(c[y]*(-c[x]-2*s[(x+y)%4])*(-s[x]+c[(x+y)%4])
            for x in range(4) for y in range(4)),16)
    assert p==F(1,4)
    for n in range(-9,10):
        for f in range(-9,10):
            q=F(n,3);v=F(f,4)
            assert v*v-(-q*q-2*q*v)==(q+v)**2
    # Unit-shell Beltrami u=(sin z,cos z,0), ν=1/10 at t=0:
    # P=1, Z=1/2, H_near=-1/10, H_near'=1/50, Q_near'=-2/25.
    nu=F(1,10);Z=F(1,2);H=-nu;Zd=-nu;Hd=2*nu**2
    Qd=Hd/Z**2-2*H*Zd/Z**3
    assert H<0 and Hd>0 and Qd==F(-2,25)
    report=dict(scope='FINITE_EXACT_RATIONAL_CHECKS_NO_NEW_SAT_SEARCH',
      seed_period_mean_B=str(p), beltrami=dict(H_near=str(H),H_near_prime=str(Hd),Q_near_prime=str(Qd)),
      identity='q_far^2−(−q_near²−2q_near q_far)=(q_near+q_far)^2')
    if out:(out/'dissipation-exact.json').write_text(json.dumps(report,indent=2)+'\n')
    print('DISSIPATION11 exact',report)

def checkpoint(u,nu):
    initial=u.shape[-1];n=128;assert initial==96
    k_original=np.rint(np.fft.fftfreq(initial)*initial)
    for axis in (1,2,3):
        assert np.max(np.abs(np.take(u,np.flatnonzero(abs(k_original)>31),axis=axis)))<1e-12
    assert n>4*31
    a=pad(u,n)
    k0=np.rint(np.fft.fftfreq(n)*n)
    k=(k0[:,None,None],k0[None,:,None],k0[None,None,:])
    q2=sum(x*x for x in k);mask=(abs(k[0])<=31)&(abs(k[1])<=31)&(abs(k[2])<=31)
    def ir(a):return np.fft.ifftn(a,axes=(-3,-2,-1),norm='forward').real
    def fr(y):return np.fft.fftn(y,axes=(-3,-2,-1),norm='forward')
    def curl(a):return np.array([1j*(k[i-2]*a[i-1]-k[i-1]*a[i-2]) for i in range(3)])
    def proj(a):
        l=sum(k[i]*a[i] for i in range(3))/np.where(q2>0,q2,1.)
        return np.array([a[i]-k[i]*l for i in range(3)])*mask
    def rate_D(w,r):return float(2*nu*np.sum(q2*np.real(np.sum(np.conj(w)*curl(r),axis=0))))
    w=curl(a);v=ir(a);om=ir(w)
    raw=np.array([-fr(sum(v[j]*ir(1j*k[j]*a[i]) for j in range(3)))*mask for i in range(3)])
    nonlinear=proj(raw);pressure=nonlinear-raw;visc=-nu*q2*a
    assert np.max(abs(curl(pressure)))<1e-8*(1+np.max(abs(raw)))
    rotational=proj(fr(np.cross(v,om,axisa=0,axisb=0,axisc=0)))
    assert np.max(abs(rotational-nonlinear))<1e-8*(1+np.max(abs(nonlinear)))
    ut=nonlinear+visc
    dbase=float(nu*np.sum(q2*np.sum(abs(w)**2,axis=0)))
    dtadv=rate_D(w,raw); dtvisc=rate_D(w,visc); dt=rate_D(w,ut)
    assert abs(dt-dtadv-dtvisc)<1e-8*(1+abs(dtadv)+abs(dtvisc))
    # Independently integrate physical gradient production/destruction.
    advstretch=0.;advdeform=0.
    for j in range(3):
        dw=ir(1j*k[j]*w)
        for i in range(3):
            for l in range(3):
                g=ir(1j*k[l]*a[i]);dg=ir(-k[j]*k[l]*a[i])
                dlw=ir(1j*k[l]*w[i])
                advstretch+=2*nu*float(np.mean(dw[i]*(dg*om[l]+g*dw[l])))
                advdeform-=2*nu*float(np.mean(dw[i]*ir(1j*k[j]*a[l])*dlw))
    assert abs(dtadv-advstretch-advdeform)<1e-7*(1+abs(dtadv)+abs(advstretch)+abs(advdeform))
    def S_at(field,near,i,j):return ir(.5j*near*(k[j]*field[i]+k[i]*field[j]))
    def bfun(field,near):
        wf=ir(curl(field))
        return sum(float(np.mean((1 if i==j else 2)*wf[i]*wf[j]*S_at(field,near,i,j))) for i in range(3) for j in range(i,3))
    def derivative(r,near):
        dw=ir(curl(r)); val=0.
        for i in range(3):
            for j in range(i,3):
                T=S_at(a,near,i,j);Tr=S_at(r,near,i,j)
                val+=(1 if i==j else 2)*float(np.mean((dw[i]*om[j]+om[i]*dw[j])*T+om[i]*om[j]*Tr))
        return val
    Z=float(np.mean(np.sum(om*om,axis=0))/2); records=[]
    B=bfun(a,np.ones_like(q2))
    for R in (.25,.5,1.,2.):
        near=1-filter_s(R*np.sqrt(q2)); b=bfun(a,near)
        p=derivative(pressure,near);v1=derivative(visc,near);adv=derivative(raw,near)
        bdt=derivative(ut,near)
        assert abs(bdt-p-v1-adv)<1e-8*(1+abs(p)+abs(v1)+abs(adv))
        step=1e-4/max(1.,np.max(abs(ut))/max(np.max(abs(a)),1e-20))
        fd=(bfun(a+step*ut,near)-bfun(a-step*ut,near))/(2*step)
        assert abs(fd-bdt)<1e-5*(1+abs(fd)+abs(bdt))
        H=b-dbase;qn=H/Z**2;qf=(B-b)/Z**2;un=(bdt-dt)/Z**3
        records.append(dict(radius=R,B_near=b,B_far=B-b,H_near=H,Q_near=qn,U_near=un,
          Qnear_tau=un-2*(qn+qf)*qn,active_U_near=un if H>0 else 0.,
          B_near_prime=bdt,B_prime_adv_filtered=adv,B_prime_pressure_filtered=p,B_prime_viscous=v1,
          minus_D_prime_stretch=-advstretch,minus_D_prime_velocity_gradient=-advdeform,minus_D_prime_viscous=-dtvisc,
          D_prime_nonlinear=dtadv,finite_difference_defect=fd-bdt))
    return dict(Z=Z,D=dbase,B=B,rad=records)

def replay(fields,meta,out):
    info=json.loads(meta.read_text());a=[]
    with np.load(fields,allow_pickle=False) as z:
        assert set(z.files)=={f"u_{r['index']}" for r in info['rows']}
        for r in info['rows']:
            res=checkpoint(z[f"u_{r['index']}"],info['meta']['nu'])
            assert abs(2*res['Z']/info['meta']['Y0']-r['Y_ratio'])<1e-10
            a.append(dict(index=r['index'],archive_turnover_time=r['tau'],**res))
            print('DISSIPATION11',r['index'],[(x['radius'],round(x['H_near'],3),round(x['U_near'],5)) for x in res['rad']],flush=True)
    (out/'dissipation-fields.json').write_text(json.dumps(dict(scope='ARCHIVE_PERIODIC_PROJECTED_FOUR_INITIAL_JETS',
        rows=a,warning='Instantaneous derivatives at four states on one trajectory; no time integral or moving-core flux reconstructed.'),indent=2,allow_nan=False)+'\n')
    flat=[dict(index=row['index'],archive_turnover_time=row['archive_turnover_time'],Z=row['Z'],D=row['D'],B=row['B'],**values)
          for row in a for values in row['rad']]
    with (out/'dissipation-fields.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(flat[0]));writer.writeheader();writer.writerows(flat)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('out','fields','meta'):p.add_argument('--'+k,type=Path)
    p.add_argument('--exact',action='store_true'); a=p.parse_args()
    if a.out:a.out.mkdir(parents=True,exist_ok=False)
    if a.exact:exact(a.out)
    else:replay(a.fields,a.meta,a.out)
