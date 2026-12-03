#!/usr/bin/env python3
"""Closed-cycle research: R3 conditional inequalities and pinned T3 archive replay."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import argparse, hashlib, json, math, zipfile

PINS = {
    'hy-tail05-gaussian-control': 'cd712f9517c68e70369c1ff3d3f352ed0276f24ea2199c2b2c8fab28dace86f0',
    'hy-tail05-low-visc48': '45dbb1eef87623020258474381c75080b3a1107a316103ebb4ede23fdcc203d3',
    'hy-tail05-tg32': '92e0fbc5401d9fcc782330d29e35524b6f111972649c9262e0643dadd7ff4655',
    'hy-tail05-tg48-time': 'b2747c602c53065d13c903c469a6191cecee4f41b5c1d667393a6aaa4947c899',
    'hy-tail05-tg48': 'be4868b2918a548fe51cbac96adb435c05fa57a7c8acfafc789b3fd27d098c15',
    'hy-tail05-tg64': '77156ec5d90bc7641ffeaf12ceba6f5fcd0a1fdf18b7c846e0ed6cb286968ca8',
}

def req(ok,msg):
    if not ok: raise ValueError(msg)

def positive(x): return max(x,0)

def first_stop(gs):
    return next((j for j,g in enumerate(gs) if g<=0),None)

def chain(gs):
    m=first_stop(gs)
    req(m is not None,'unresolved full tail: no stop')
    return [positive(gs[j])-positive(gs[j+1]) for j in range(m)]

def exact():
    n=0
    for gs in product(map(F,(-2,-1,0,1,2)),repeat=5):
        if first_stop(gs) is None: continue
        inc=chain(gs)
        assert sum(inc)==positive(gs[0])
        for j,x in enumerate(inc):
            assert positive(x)<=positive(gs[j]-gs[j+1])
        n+=1
    cs=0
    for nu,k,h0,e0 in product(map(F,(1,2,4)),map(F,(1,2,8)),map(F,(1,2,4)),map(F,(0,F(1,4),1))):
        dt=(F(1,7),F(2,7),F(4,7)); H=[400*nu**2*k+4*h0*h0+i for i in range(3)]
        root=[h0,h0*2,h0]; eta=[e0,F(1,2),1-e0]
        b=2*nu*sum(t*x for t,x in zip(dt,H))
        d=2*nu*sum(t*a*a*r*r for t,a,r in zip(dt,eta,root))
        I=sum(t*a*r for t,a,r in zip(dt,eta,root))
        assert I*I<=b*d/(1600*nu**4*k)
        cs+=1
    # Gaussian initial concentration: P=16*(pi/3)^(3/2), E=31/8*(pi/2)^(3/2),
    # Z=247/8*(pi/2)^(3/2), Q=2525/8*(pi/2)^(3/2). At nu=1.
    # Uniformly for k<=2^n, u_b(x)=b^(3/2)u(b*x), b=(100*2^n)^2.
    conc=0
    for nmax in range(16):
        q=100*2**nmax; b=q*q
        for j in range(nmax+1):
            k=2**j
            lower=b**4*(16*q-F(2525,2))-F(247,6)*k**3*b**2
            assert lower>0
            conc+=1
    # Adversarial scalar ledger, NOT a velocity or PDE solution.
    # nu=1, Z'=a Z^3, Q=a Z^3, P=3Q, a=1/80^4,
    # E=1+2/(a Z), Z0=6400. The artificial single-shell assignment
    # k_eff=Z/6400 is bookkeeping, not a realizable continuum spectrum.
    a=F(1,80**4); E0=F(12801); z0=F(6400); cost=F(0); time=F(0)
    assert (3*F(1,80))**4 < F(1,11)**4
    for j in range(64):
        k=F(2)**j; z=z0*k
        q=a*z**3; p=3*q; g=p-2*q
        assert g==a*z**3 and q==z*k*k
        e=1+2/(a*z); e1=1+1/(a*z)
        dt=F(3,8)/k**2; de=e-e1
        assert de==6400/k and e*q>=z*z
        assert p**4 < F(1,11)**4*(z*q)**3
        # On its active shell, eta >= 1/80 since 2 sqrt(7)/(3 pi)<1.
        # b_j=12800/k and d_eff_j >= (6400/k)/6400 = 1/k.
        assert k*k*(12800/k)*(1/k)==12800
        time+=dt; cost+=de
    assert time<F(1,2) and cost<E0-1
    rejected=0
    for gs in ([],[1],[2,3]):
        try: chain(gs)
        except ValueError: rejected+=1
        else: raise AssertionError('open tail accepted')
    out=dict(status='PASS',chain_fixtures=n,weighted_cs_fixtures=cs,
        fixed_energy_concentration_fixtures=conc,scalar_doubling_fixtures=64,
        negative_controls=rejected,scalar_limit_time='1/2',scalar_limit_energy_cost='12800',
        scope='EXACT_ALGEBRA_AND_SCALAR_OBSTRUCTION_ONLY',universal_regularity='UNKNOWN')
    print('CLOSED_CYCLE01_EXACT',json.dumps(out,sort_keys=True));return out

def load(root,name):
    z=root/(name+'.zip'); p=root/name/'numeric.json'
    if z.exists():
        with zipfile.ZipFile(z) as f: raw=f.read('numeric.json')
    else: raw=p.read_bytes()
    req(hashlib.sha256(raw).hexdigest()==PINS[name],'source hash mismatch: '+name)
    return json.loads(raw)

def interp_positive_interval(x,y):
    if x<=0 and y<=0: return 0.,0.
    if x>0 and y>0: return 0.,1.
    u=-x/(y-x)
    return (0.,u) if x>0 else (u,1.)

def archive(root,name):
    data=load(root,name); s=data['summary']; rows=data['rows']
    req(s['scope']=='T3_NUMERICAL_PROXY_ONLY','scope')
    req(s['quality']=='PASS','parent numerical quality')
    nu=s['nu']; E0=s['E0']; zs=nu**4/E0; z0=rows[0]['Z']
    ks=[x['k'] for x in rows[0]['k_rows']]
    req(all(b==2*a for a,b in zip(ks,ks[1:])),'non-dyadic cutoff')
    signed={str(k):0 for k in ks}; amp={str(k):0 for k in ks}
    unresolved_signed=unresolved_amp=0; raw_unresolved=0; balance=0.; zin=0
    values=[]; max_ratio={str(k):None for k in ks}
    for r in rows:
        v=r['k_rows']; req([x['k'] for x in v]==ks,'cutoff mismatch')
        req(all(math.isfinite(x) for x in (r['t'],r['E'],r['Z'],r['P'],r['D'])),'nonfinite')
        G=[x['signed_high'] for x in v]; D=[2*nu*x['Qh'] for x in v]
        req(all(x['H']>=0 and x['Qh']>=0 for x in v),'negative moment')
        req(all(math.isfinite(g) for g in G),'nonfinite G')
        m=first_stop(G)
        robust=next((j for j,g in enumerate(G) if D[j]>1e-10*max(1,r['D']) and g<=-1e-7*D[j]),None)
        am=next((j for j,x in enumerate(v) if x['H']<=.999999*400*nu**2*ks[j]),None)
        if robust is None: unresolved_signed+=1
        else: signed[str(ks[robust])]+=1
        if am is None: unresolved_amp+=1
        else: amp[str(ks[am])]+=1
        if m is None: raw_unresolved+=1; gaps=[]
        else:
            gaps=chain(G)
            req(abs(sum(gaps)-positive(G[0]))<=1e-10*max(1,abs(G[0])),'telescoping')
            for j,gap in enumerate(gaps):
                req(positive(gap)<=positive(G[j]-G[j+1])+1e-9*max(1,abs(G[j])),'positive-part bound')
        denom=(r['Z']+zs)*(1+math.log1p(r['Z']/zs))
        values.append((r['t'],(r['P']-r['D']-G[0])/denom,G[0]/denom,positive(G[0])/denom))
        for j,x in enumerate(v):
            if D[j]>1e-10*max(1,r['D']):
                ratio=(G[j]+D[j])/D[j]; key=str(ks[j]); old=max_ratio[key]
                max_ratio[key]=ratio if old is None else max(old,ratio)
                zin+=int(G[j]<-1e-7*D[j] and x['energy_tail_flux']>x['energy_tail_diss'])
            ef,ed,hf,hd=[r['integrated_tail_budgets'][i][j] for i in range(4)]
            first=rows[0]['k_rows'][j]
            balance=max(balance,abs(x['E_tail']-first['E_tail']-ef+ed)/E0,
                        abs(x['H']-first['H']-hf+hd)/max(1,z0))
    req(balance<1e-5,'independent endpoint balance')
    bd=[]
    for j,k in enumerate(ks[:-1]):
        bs=ba=ds=dur=0.
        for a,b in zip(rows,rows[1:]):
            dt=b['t']-a['t'];req(dt>0,'nonmonotone samples')
            v,w=a['k_rows'],b['k_rows']; h0=v[j]['H'];h1=w[j]['H']
            lo,hi=0.,1.
            for i in range(j+1):
                l,r=interp_positive_interval(v[i]['signed_high'],w[i]['signed_high']);lo=max(lo,l);hi=min(hi,r)
            def lin(x,y,l,r): return dt*max(0,r-l)*(x+(y-x)*(l+r)/2)
            if hi>lo:
                dur+=dt*(hi-lo);bs+=2*nu*lin(h0,h1,lo,hi)
                ds+=2*nu*lin(h0-v[j+1]['H'],h1-w[j+1]['H'],lo,hi)
            l,r=interp_positive_interval(h0-400*nu**2*k,h1-400*nu**2*k)
            ba+=2*nu*lin(h0,h1,l,r)
        bd.append(dict(k=k,active_signed_tail_interp=bs,active_amplitude_tail_interp=ba,
                       active_signed_shell_interp=ds,active_signed_duration_interp=dur))
    def trap(i):return sum((b[0]-a[0])*(a[i]+b[i])/2 for a,b in zip(values,values[1:]))
    out=dict(name=name,samples=len(rows),nu=nu,n=s['n'],signed_stop_samples=signed,
        amplitude_stop_samples=amp,unresolved_signed=unresolved_signed,
        unresolved_amplitude=unresolved_amp,raw_unresolved=raw_unresolved,
        positive_energy_input_while_pure_high_damped=zin,max_pure_ratio=max_ratio,
        independent_tail_balance_error=balance,active_budget_interp=bd,
        base_clock_trapezoid=trap(1),signed_high_clock_trapezoid=trap(2),positive_high_clock_trapezoid=trap(3),
        scope='PINNED_T3_ARCHIVE_SAMPLES_NOT_R3_OR_CONTINUOUS_CERTIFICATE')
    print('CLOSED_CYCLE01_ARCHIVE',json.dumps(out,sort_keys=True));return out

def main():
    p=argparse.ArgumentParser();p.add_argument('--archives',type=Path);p.add_argument('--out',type=Path);a=p.parse_args()
    report={'exact':exact()}
    if a.archives:
        rows=[archive(a.archives,name) for name in sorted(PINS)]
        report['archives']=rows
        report['summary']=dict(samples=sum(r['samples'] for r in rows),
            signed_k1=sum(r['signed_stop_samples'].get('1.0',0) for r in rows),
            signed_k2=sum(r['signed_stop_samples'].get('2.0',0) for r in rows),
            unresolved_signed=sum(r['unresolved_signed'] for r in rows),
            unresolved_amplitude=sum(r['unresolved_amplitude'] for r in rows),
            universal_regularity='UNKNOWN',continuous_R3_source='NOT_RUN',native_new_decision='NOT_RUN')
        print('CLOSED_CYCLE01_RESULT',json.dumps(report['summary'],sort_keys=True))
    if a.out:
        a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(report,indent=2,sort_keys=True))
if __name__=='__main__':main()
