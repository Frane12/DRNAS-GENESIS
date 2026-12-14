"""WINDOW65: frozen FT31-J periodic snapshot audit. No DNS evolution or R3 inference."""
import argparse, hashlib, io, json, math, zipfile
from pathlib import Path
import numpy as np
from scipy import fft
HASH={'n96':'d34b613ff4855ad58b10a9323a3cbbfb06b29cee5a9e1584f98a1a5a88bff7ff',
'n96fine':'2cf7e60e422af8440f44324308bc4d80a535d0bd2abcbf2ab302da74fc8634be',
'n128fine':'bf51f89b014e320c423e9264eff5f1b9de6e3f84d9f525f280a554a5ce9a2bb1'}
RHO=1/16; D0=31/32; D1=19/8
TIMES=[round(8.8+i/10,1) for i in range(8)]
KEYS=['Z','Ja','Jb','Jll','Jlh','Jhh','f','P0','P1','reserve']
def verify_close(x,y,scale=1.):
    err=abs(x-y);assert err<=1e-9*max(scale,abs(x),abs(y)),(x,y,err)
    return err

def snapshot(v,n,t,nu,tag):
    k=np.array(np.meshgrid(fft.fftfreq(n,1/n),fft.fftfreq(n,1/n),fft.rfftfreq(n,1/n),indexing='ij'))
    x=np.sum(k*k,axis=0); rad=np.sqrt(x);safe=np.where(x>0,x,1);mask=np.max(abs(k),axis=0)<n/3
    wt=np.ones(n//2+1);wt[1:-1]=2
    def inv(a):return fft.irfftn(a,s=(n,n,n),axes=(-3,-2,-1),workers=2)*n**3
    def hat(a):return fft.rfftn(a,axes=(-3,-2,-1),workers=2)/n**3
    def ip(a,b):return float(np.sum((a.conj()*b).real*wt))
    def norm(a):return math.sqrt(max(0,ip(a,a)))
    def proj(a):return (a-k*np.sum(k*a,axis=0)/safe)*mask
    def rot(a):
        u=inv(a);o=inv(1j*np.cross(k,a,axisa=0,axisb=0,axisc=0))
        return proj(hat(np.cross(u,o,axisa=0,axisb=0,axisc=0)))
    def adv(a,b):
        u=inv(a);out=np.zeros_like(u)
        for j in range(3):out+=u[j]*inv(1j*k[j]*b)
        return -proj(hat(out))
    def l1grad(a):return float(np.sum(rad*np.sqrt(np.sum(np.abs(a)**2,axis=0))*wt))
    assert norm(v-proj(v))<1e-9
    N=adv(v,v);NR=rot(v);err0=norm(N-NR);assert err0<1e-8
    E=ip(v,v)/2; G=ip(v,x*v);energy=abs(ip(v,N));assert energy<1e-8
    rows=[]
    for K in (8,16,32):
        # Fixed K0=1/8; strict a=P_{<Q}u. x^3<Q^6=K^4/64 avoids boundary ambiguity.
        Q=(K*K/8)**(1/3);assert Q<=K/4+1e-12
        low=v*(x**3<K**4/64);b=v-low
        X=x/K**2;U=np.clip((4*X-1)/3,0,1);W=np.clip((X-1)/3,0,1);V=W-RHO*U
        w=V*v;assert norm(V*low)<1e-12
        nb=rot(b);nb_adv=adv(b,b);errb=norm(nb-nb_adv);assert errb<1e-8
        J=ip(w,N);Jb=ip(w,nb);Ja=J-Jb
        direct=ip(w,adv(low,v)+adv(v,low))
        esplit=verify_close(Ja,direct)
        buf=v*(rad>=K/2-Q);remote_cap=((2/3)*(2+Q/K)+15/16)*l1grad(low)*ip(buf,buf)
        assert abs(Ja)<=remote_cap+1e-9
        # Complementary output: the constant multiplier contributes no self work.
        complement=ip((V-(1-RHO))*b,nb);ecomp=verify_close(Jb,complement)
        hi=b*(x>=4*K*K);lo=b-hi
        nhh=rot(hi);nll=rot(lo)
        Jhh=ip(w,nhh);Jll=ip(w,nll);Jlh=ip(w,nb-nhh-nll)
        epart=verify_close(Jb,Jhh+Jll+Jlh)
        # For two high inputs the high test cancels by energy conservation.
        wl=V*lo;elocal=verify_close(Jhh,ip(wl,nhh))
        high_cap=l1grad(wl)*ip(hi,hi)
        assert abs(Jhh)<=high_cap+1e-9
        B=ip(v,U*v)/2;Z=ip(v,V*v)/2
        h=np.divide(W,U,out=np.zeros_like(U),where=U>0)
        q=ip(v,W*v)/(2*B) if B else 0.
        var=ip(v,U*(h-q)**2*v)/(2*B) if B else 0.
        gap=ip(v,U*(X-1-3*h)*(h-RHO)*v)/(2*B) if B else 0.
        assert gap>=-1e-11
        D=ip(v,x*w);quad=6*nu*K*K*Z*Z/B if B else 0.
        variance=6*nu*K*K*B*var;reserve=quad+2*nu*K*K*B*gap
        f=Jb-variance
        P0=J-nu*D+D0*nu*K*K*Z;P1=J-nu*D+D1*nu*K*K*Z
        erad=verify_close(P1,Ja+f-reserve)
        rows.append(dict(tag=tag,n=n,t=t,nu=nu,K=K,Q=Q,E=E,G=G,B=B,Z=Z,
            Ja=Ja,Jb=Jb,Jll=Jll,Jlh=Jlh,Jhh=Jhh,f=f,P0=P0,P1=P1,
            reserve=reserve,quad=quad,variance=variance,gap=gap,remote_cap=remote_cap,
            high_cap=high_cap,operator_defect=max(err0,errb),identity_defect=max(esplit,ecomp,epart,elocal,erad),
            energy_defect=energy,active=bool(Z>0),radial_max_retained=float(np.max(rad[mask]))))
    return rows

def archived(root,tag):
    path=root/f'ft31j-{tag}.zip'
    with path.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==HASH[tag]
    rows=[];seen=[]
    with zipfile.ZipFile(path) as z:
        names=sorted(s for s in z.namelist() if s.endswith('.npz') and any(f'{t:.5f}' in s for t in TIMES))
        assert len(names)==8,(tag,names)
        for name in names:
            with np.load(io.BytesIO(z.read(name)),allow_pickle=False) as d:
                n=int(d['n']);nu=float(d['nu']);t=float(d['t']);v=d['V']/n**3
            tt=min(TIMES,key=lambda x:abs(x-t));assert abs(tt-t)<1e-8 and abs(nu-.003)<1e-12
            assert tt not in seen;seen.append(tt)
            rows.extend(snapshot(v,n,tt,nu,tag))
            print('WINDOW65_STATE',tag,tt,'rows',len(rows),flush=True)
    assert sorted(seen)==TIMES
    return rows

def lin_integral(ts,fs,s,t,lam):
    # Exact formula for piecewise linear interpolation, evaluated in floating point.
    if t<=s:return 0.
    cuts=[s]+[x for x in ts if s<x<t]+[t];v=0.
    for a,b in zip(cuts,cuts[1:]):
        h=b-a;z=lam*h
        e=math.exp(-z);A=-math.expm1(-z)/lam
        if abs(z)<1e-4:
            B=h*h*(.5-z/6+z*z/24-z**3/120+z**4/720)
        else:B=(z+math.expm1(-z))/(lam*lam)
        f0=float(np.interp(a,ts,fs));f1=float(np.interp(b,ts,fs))
        v=e*v+f0*A+(f1-f0)*B/h
    return v

def sampled_windows(rs):
    ts=[r['t'] for r in rs];zs=[r['Z'] for r in rs];nu=rs[0]['nu'];K=rs[0]['K']
    tau=1/(nu*K*K);lam=D0/tau;factor=K/nu**2
    # Positive-excursion start on the piecewise-linear Z reconstruction.
    active=[];full=[];balance=[]
    fs=[r['f'] for r in rs];p0=[r['P0'] for r in rs];p1=[r['P1'] for r in rs]
    for i in range(1,len(ts)):
        s,t=ts[i-1:i+1]
        balance.append([abs(zs[i]-math.exp(-lam*(t-s))*zs[i-1]-lin_integral(ts,p0,s,t,lam)),
            abs(zs[i]-math.exp(-D1/tau*(t-s))*zs[i-1]-lin_integral(ts,p1,s,t,D1/tau))])
    for i,t in enumerate(ts):
        if zs[i]<=0 or i==0:continue
        j=i
        while j>0 and zs[j-1]>0:j-=1
        left=ts[0] if j==0 else ts[j-1]+(ts[j]-ts[j-1])*(-zs[j-1])/(zs[j]-zs[j-1])
        start=max(left,t-tau)
        if t<=start:continue
        # For each sampled ending time, optimize starts over knots, clipped start,
        # and roots of the piecewise-linear signed integrand.
        cuts=[start]+[x for x in ts if start<x<t]+[t]
        candidates=cuts.copy()
        for a,b in zip(cuts,cuts[1:]):
            fa,fb=float(np.interp(a,ts,fs)),float(np.interp(b,ts,fs))
            if fa*fb<0:candidates.append(a+(b-a)*(-fa)/(fb-fa))
        score,smax=max((lin_integral(ts,fs,s,t,lam),s) for s in candidates)
        score=max(0.,score)
        positive_upper=max(0.,lin_integral(ts,[max(0.,v) for v in fs],start,t,lam))
        assert score<=positive_upper+1e-9
        record=dict(end=t,start=smax,positive_start=left,window_available=t-start,normalized_signed=factor*score,
            normalized_clipped_upper=factor*positive_upper,
            component_impulses={key:factor*lin_integral(ts,[r[key] for r in rs],smax,t,lam) for key in ('Ja','Jb','Jll','Jlh','Jhh','variance','reserve')})
        active.append(record)
        if t-tau>=left-1e-10:full.append(dict(end=t,normalized_signed=factor*lin_integral(ts,fs,t-tau,t,lam)))
    return dict(K=K,tau=tau,archive_span=ts[-1]-ts[0],active_endpoints=len(active),full_positive_sampled_endpoints=len(full),
        all_full_sampled_endpoints=sum(t-tau>=ts[0]-1e-10 for t in ts),max_sampled_signed=max([0.]+[a['normalized_signed'] for a in active]),
        max_sampled_full_positive=max([0.]+[a['normalized_signed'] for a in full]) if full else None,
        max_adjacent_balance_defect_old=max([v[0] for v in balance],default=0.),
        max_adjacent_balance_defect_new=max([v[1] for v in balance],default=0.),active=active,full=full)

def selftest():
    lam=2.;ts=[0.,.5,1.];fs=[3.]*3
    assert abs(lin_integral(ts,fs,0.,1.,lam)-3*(-math.expm1(-2))/2)<1e-14
    assert abs(lin_integral([0.,1.],[0.,1.],0.,1.,2.)-(1+math.exp(-2))/4)<1e-14
    assert abs(lin_integral(ts,[-2.,0.,2.],0.,1.,lam)-(2*lin_integral([0.,1.],[0.,2.],0.,1.,lam)-2*(-math.expm1(-2))/2))<1e-14
    print('WINDOW65_SELFTEST_PASS',flush=True)

def main():
    a=argparse.ArgumentParser();a.add_argument('--root',type=Path);a.add_argument('--out',type=Path);a.add_argument('--selftest',action='store_true');args=a.parse_args();selftest()
    if args.selftest:return
    assert args.root and args.out
    rows=[r for tag in HASH for r in archived(args.root,tag)]
    assert len(rows)==72
    windows=[dict(tag=tag,**sampled_windows(sorted([r for r in rows if r['tag']==tag and r['K']==K],key=lambda x:x['t']))) for tag in HASH for K in (8,16,32)]
    paired=[]
    for label,ta,tb in [('temporal','n96','n96fine'),('spatial','n96fine','n128fine')]:
        for K in (8,16,32):
            aa=sorted([r for r in rows if r['tag']==ta and r['K']==K],key=lambda x:x['t']);bb=sorted([r for r in rows if r['tag']==tb and r['K']==K],key=lambda x:x['t'])
            assert [r['t'] for r in aa]==[r['t'] for r in bb]
            differences={key:dict(max_abs=max(abs(x[key]-y[key]) for x,y in zip(aa,bb)),
                max_symmetric_rel=max(abs(x[key]-y[key])/max(abs(x[key]),abs(y[key]),1e-12) for x,y in zip(aa,bb)),
                resolved_sign_flips=sum(x[key]*y[key]<0 and min(abs(x[key]),abs(y[key]))>1e-10 for x,y in zip(aa,bb))) for key in KEYS}
            paired.append(dict(kind=label,K=K,metrics=differences))
    out=dict(scope='24 frozen periodic states, normalized T3 spatial means; piecewise linear sampled-ending window diagnostics only; no R3 comparison or certified continuous maximum',rows=rows,windows=windows,paired=paired,
        max_identity_defect=max(r['identity_defect'] for r in rows),max_operator_defect=max(r['operator_defect'] for r in rows),global_R3='OPEN',uniform_H_K='OPEN',new_DNS='NOT_RUN')
    args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('WINDOW65_FINAL',json.dumps(dict(rows=len(rows),max_identity_defect=out['max_identity_defect'],max_operator_defect=out['max_operator_defect'],windows=[{k:v for k,v in w.items() if k not in ('active','full')} for w in windows],paired=paired)),flush=True)
if __name__=='__main__':main()
