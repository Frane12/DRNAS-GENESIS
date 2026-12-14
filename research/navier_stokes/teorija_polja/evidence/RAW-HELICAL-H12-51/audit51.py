"""H12 and predeclared wide-band tests. Sampled Fourier-Galerkin, not a PDE certificate."""
import argparse, hashlib, json, sys
from pathlib import Path
from fractions import Fraction
import numpy as np
from scipy.integrate import trapezoid
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'RAW-MODAL-RADIAL-HELICAL50'))
from modal_audit import Grid, ip, fft, ifft
from helical_audit import split

def exact():
    n=0
    for bp in range(11):
        for bm in range(11):
            for kp in range(11):
                for km in range(11):
                    assert min(bp*kp,bm*km)*(kp+km)<=(bp+bm)*kp*km
                    n+=1
    return n

def frozen(g,path):
    raw=Path(path).read_bytes();d=json.loads(raw)
    assert d['source_commit']=='1f98b388d81363e0680b3d82225e2a05ede5d031' and d['case']['seed']==417150
    assert Fraction(d['h'])==Fraction(25,576)
    u=np.zeros((g.n,g.n,g.n,3),complex)
    for row in d['rows']:
        k=np.array(row['k'],dtype=int);v=np.array([float(Fraction(x)) for x in row['v']])
        assert g.mask[tuple(k%g.n)]
        u[tuple(k%g.n)]=v[:3]+1j*v[3:]
    return u,hashlib.sha256(raw).hexdigest()

def broad(g,seed,ratio):
    # Same deterministic list of nonzero modes and polarizations on every grid.
    rng=np.random.default_rng(seed);u=np.zeros((g.n,g.n,g.n,3),complex)
    for a in range(-8,9):
        for b in range(-8,9):
            for c in range(-8,9):
                k=np.array([a,b,c]);s=int(k@k)
                if not 4<=s<=64 or (a,b,c)<tuple(-k):continue
                v=rng.normal(size=3)+1j*rng.normal(size=3)
                v-=k*np.dot(k,v)/s;v*=np.exp(-s/64)
                u[tuple(k%g.n)]=v;u[tuple(-k%g.n)]=v.conj()
    vp,vm=split(g,u)
    u=vp/np.sqrt(ip(vp,vp))+ratio*vm/np.sqrt(ip(vm,vm))
    return u/np.sqrt(ip(u,u))

def shell(g,u,f):
    s=g.s.ravel();n=int(s.max())+1
    m=np.bincount(s,weights=np.sum(abs(u)**2,axis=-1).ravel(),minlength=n)
    j=np.bincount(s,weights=np.sum((u.conj()*f).real,axis=-1).ravel(),minlength=n)
    return m,j

def diagnostic(g,u,nu):
    rad=np.sqrt(np.arange(int(g.s.max())+1));r=np.sqrt(g.s)
    N=g.N(u)*g.mask[...,None];omega=g.curl(u);vp,vm=split(g,u);wp=g.curl(vp);wm=g.curl(vm)
    m,j=shell(g,u,N)
    E=float(m.sum()/2);C=float(rad@m/2);Z=float((rad**2)@m/2);B=float((rad**3)@m/2);pal=float((rad**4)@m)
    lam=Z/C;work=(rad-lam)*j;w=rad*m;pos=np.where(work>0,j,0.)
    kw=np.divide(pos**2,w,out=np.zeros_like(w),where=w>0)
    kr=float(kw.sum());loss=float(np.maximum(-work,0).sum())
    pc=float(rad@j);P=float((rad**2)@j);cp=pc-2*nu*B
    U=ifft(u)
    sector=[]
    for a,other in [(vp,wm),(vm,wp)]:
        f=g.proj(fft(np.cross(U,ifft(other))))*g.mask[...,None]
        ma,ja=shell(g,a,f);ww=rad*ma
        kval=float(np.divide(np.maximum(ja,0)**2,ww,out=np.zeros_like(ww),where=ww>0).sum())
        sector.append(dict(C=float(rad@ma/2),Z=float((rad**2)@ma/2),B=float((rad**3)@ma/2),K=kval,J=float(rad@ja)))
    plus,minus=sector;kp,km=plus['K'],minus['K']
    kh=4*kp*km/(kp+km) if kp+km>0 else 0.
    kpair=4*min(plus['B']*kp,minus['B']*km)/B if B>0 else 0.
    kmin=min(kr,kpair)
    # Padded quadratic output (no alias on the full product support).
    pg=Grid(2*g.n);v=g.pad(u,pg);full=pg.N(v)
    inv=np.sqrt(pg.inv);fullcap=ip(inv[...,None]*full,full)
    ix=np.rint(np.fft.fftfreq(g.n)*g.n).astype(int)%(2*g.n)
    inside=full[np.ix_(ix,ix,ix)]*g.mask[...,None]
    consistency=np.sqrt(ip(inside-N,inside-N))
    retain=g.pad(np.broadcast_to(g.mask[...,None],u.shape).astype(complex),pg).real[...,0]>0
    outside=full*(~retain)[...,None]
    outside_norm=np.sqrt(ip(outside,outside))
    edge=np.max(abs(g.k),axis=-1)>=.8*(g.n-1)/3
    edgeJ=float(np.sum((g.s**2)*np.sum(abs(u)**2,axis=-1)*edge)/max(pal,1e-300))
    div=float(np.max(abs(np.sum(g.k*u,axis=-1))))
    scale=max(1.,abs(pc),B,kr,kh,kpair,fullcap,pal)
    defects=dict(energy=abs(float(j.sum())),helicity=abs(ip(omega,N)),cross=max(abs(pc-2*plus['J']),abs(pc-2*minus['J'])),partition=max(abs(B-plus['B']-minus['B']),abs(C-plus['C']-minus['C'])),pair_order=max(0.,kpair-kh),pair_cauchy=max(0.,max(pc,0.)**2-2*B*kpair),radial_young=max(0.,cp+nu*B+nu*Z*Z/C+loss-kr/(2*nu)),combined_young=max(0.,cp+nu*B-kmin/(2*nu)),full_rhs=consistency,div=div)
    assert max(defects.values())<1e-9*scale,defects
    return dict(E=E,C=C,Z=Z,B=B,P=P,Pc=pc,Cprime=cp,Zprime=P-nu*pal,rho=Z/E,lambda_=lam,minority_Z=min(plus['Z'],minus['Z']),sector=sector,Krad=kr,Kh=kh,Kpair=kpair,Kmin=kmin,Kfull=fullcap,Krad_high6=float(kw[rad>6].sum()),Krad_high12=float(kw[rad>12].sum()),return_work=loss,edgeJ=edgeJ,outside_rhs=outside_norm,defects=defects)

def main():
    a=argparse.ArgumentParser();a.add_argument('--case',choices=['H12','wideA','wideB'],required=True);a.add_argument('--n',type=int,required=True);a.add_argument('--refine',type=int,required=True);a.add_argument('--input',required=True);a.add_argument('--out',required=True);args=a.parse_args()
    g=Grid(args.n)
    if args.case=='H12':
        u,sha=frozen(g,args.input);nu=.005;T=50/9;steps=512*args.refine
        cells=sorted(set(range(0,129,4))|{63,65,66,67})
        sample={cell*4*args.refine:cell for cell in cells}
    else:
        seed,ratio,nu=(515101,1.,.005) if args.case=='wideA' else (515102,.2,.002)
        u=broad(g,seed,ratio);sha=None;T=.5;steps=100*args.refine
        sample={i*5*args.refine:i for i in range(21)}
    dt=T/steps
    assert np.max(abs(np.sum(g.k*u,axis=-1)))<1e-12
    assert np.max(abs(u-np.conj(u[np.ix_((-np.arange(g.n))%g.n,(-np.arange(g.n))%g.n,(-np.arange(g.n))%g.n)])))<1e-12
    assert np.max(abs(u[~g.mask]))==0
    rows=[]
    for i in range(steps+1):
        if i in sample:
            d=diagnostic(g,u,nu);d.update(t=i*dt,cell=sample[i]);rows.append(d)
            print('HELICAL51_SAMPLE',args.case,args.n,args.refine,json.dumps({k:d[k] for k in ('t','cell','C','Z','Pc','Cprime','Krad','Kh','Kpair','Kmin','Kfull','minority_Z','edgeJ')}),flush=True)
        if i<steps:u=g.rk(u,nu,dt)
    assert len(rows)==len(sample)
    integ=lambda key:float(trapezoid([x[key] for x in rows],[x['t'] for x in rows]))
    vals={k:integ(k) for k in ('Krad','Kh','Kpair','Kmin','Kfull','Krad_high6','Krad_high12','Z','B','Cprime')}
    summary=dict(case=args.case,n=args.n,refine=args.refine,nu=nu,T=T,dt=dt,input_sha256=sha,exact_integer_cases=exact(),sample_count=len(rows),max_defect=max(max(x['defects'].values()) for x in rows),edgeJ_max=max(x['edgeJ'] for x in rows),C_growth_samples=sum(x['Cprime']>0 for x in rows),pair_tighter_samples=sum(x['Kpair']<x['Kh']-1e-15 for x in rows),helical_wins_samples=sum(x['Kpair']<x['Krad'] for x in rows),sampled_integrals=vals,relative_pair_to_harmonic=vals['Kpair']/vals['Kh'] if vals['Kh'] else None,relative_combined_to_radial=vals['Kmin']/vals['Krad'] if vals['Krad'] else None,energy_trapezoid_defect=abs(rows[-1]['E']-rows[0]['E']+2*nu*vals['Z']),critical_trapezoid_defect=abs(rows[-1]['C']-rows[0]['C']-vals['Cprime']),scope='sampled T3 Galerkin RK4; full quadratic force evaluated at retained states; no interval or R3 certificate')
    out=Path(args.out);out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(dict(summary=summary,rows=rows),indent=2,allow_nan=False)+'\n')
    print('HELICAL51_RESULT',json.dumps(summary),flush=True)
if __name__=='__main__':main()
