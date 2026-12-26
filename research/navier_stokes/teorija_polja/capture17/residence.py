"""CAPTURE17: critical residence in spectral time; replay plus fresh exact-invariant-class integrations.
All sampled quadratures are numerical, not certified bounds.
"""
import argparse,csv,importlib.util,json,math
from pathlib import Path
from fractions import Fraction as F
import numpy as np
KEYS=('t','Z','P','D','tau')
LOW,HIGH=.70,.80
def at(a,b,f):return {k:a[k]+f*(b[k]-a[k]) for k in KEYS}
def empty():return dict(time=0.,spectral_clock=0.,growth=0.,energy_clock=0.)
def ledger(rows,t0,t1):
    sums={k:empty() for k in ('low','critical','high','decay')}
    episodes=[]; current=None
    for a,b in zip(rows,rows[1:]):
        if b['t']<=t0 or a['t']>=t1:continue
        lo=max(0.,(t0-a['t'])/(b['t']-a['t']));hi=min(1.,(t1-a['t'])/(b['t']-a['t']))
        if hi<=lo:continue
        p,q=at(a,b,lo),at(a,b,hi)
        cuts=[0.,1.]
        for c in (LOW,HIGH,1.):
            x=p['D']-c*p['P'];y=q['D']-c*q['P']
            if x*y<0:cuts.append(x/(x-y))
        cuts=sorted(set(cuts))
        for l,h in zip(cuts,cuts[1:]):
            x,y=at(p,q,l),at(p,q,h);m=at(x,y,.5)
            if m['P']<=m['D']:kind='decay'
            else:
                rho=m['D']/m['P'];kind='low' if rho<LOW else ('critical' if rho<=HIGH else 'high')
            dt=y['t']-x['t']
            ds=dt*(x['D']/x['Z']+y['D']/y['Z'])/4
            growth=dt*((x['P']-x['D'])/x['Z']+(y['P']-y['D'])/y['Z'])/2
            val=dict(time=dt,spectral_clock=ds,growth=growth,energy_clock=y['tau']-x['tau'])
            for k,v in val.items():sums[kind][k]+=v
            if kind=='critical':
                if current is None:current=dict(t_start=x['t'],t_end=x['t'],**empty())
                current['t_end']=y['t']
                for k,v in val.items():current[k]+=v
            elif current is not None:
                episodes.append(current);current=None
    if current is not None:episodes.append(current)
    crit=sums['critical'];sc=crit['spectral_clock'];g=crit['growth']
    assert .5*sc-1e-10<=g<=6/7*sc+1e-10
    positive=sum(sums[k]['growth'] for k in ('low','critical','high'))
    return dict(bands=sums,critical_episodes=episodes,critical_growth_fraction=g/positive if positive>0 else 0.,
                positive_growth=positive,signed_growth=sum(x['growth'] for x in sums.values()),
                critical_max_episode_clock=max([0.]+[e['spectral_clock'] for e in episodes]),
                critical_max_episode_growth=max([0.]+[e['growth'] for e in episodes]))
def replay(f):
    s=json.loads((f/'summary.json').read_text());assert s['capture_version']==14
    with (f/'history.csv').open() as h:rows=[{k:float(a[k]) for k in KEYS} for a in csv.DictReader(h)]
    all_=ledger(rows,rows[0]['t'],rows[-1]['t'])
    all_['logZ_error']=abs(all_['signed_growth']-math.log(rows[-1]['Z']/rows[0]['Z']))
    rr=[]
    for e in s['series']['sqrt2']['records']:
        v=ledger(rows,e['t_start'],e['t_end'])
        v.update(Z_end=e['Z_end'],screen_pass=e['screen_pass'],audit_defect_max=e['audit_defect_max'],
                 tail_D_max=e['tail_D_max'],logZ_error=abs(v['signed_growth']-.5*math.log(2)))
        rr.append(v)
    o=dict(capture_version=17,case=s['case'],n=s['n'],nu=s['nu'],dt=s['dt'],seed=s['seed'],T=s['T'],
           Zmax=s['Zmax'],all=all_,records=rr,status='RESEARCH_ONLY')
    (f/'residence.json').write_text(json.dumps(o,indent=2,allow_nan=False))
    return o
def load_exact():
    p=Path(__file__).resolve().parents[1]/'capture16'/'drift.py'
    s=importlib.util.spec_from_file_location('capture16',p)
    m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def poly(d):return 2500*d**6+5000*d**5+2225*d**4-1000*d**3+1400*d**2-1840*d+208
def exact_root():
    m=load_exact();a=F(12409335,10**8);b=F(12409336,10**8)
    def drift(d):return -poly(d)/(32*(3*d+2)**2*(25*d*d+8))
    for x in [F(0),F(1,2),a,b]:
        assert F(m.exact(x)['rho_dot'])==drift(x)
    assert drift(a)<0<drift(b)
    for _ in range(70):
        c=(a+b)/2
        if poly(c)>0:a=c
        else:b=c
    o=dict(root_approx=float((a+b)/2),exact_bracket=[str(a),str(b)],
           rho='3/4',nu='1/16',drift_left=str(drift(a)),drift_right=str(drift(b)))
    print('EXACT_TANGENCY '+json.dumps(o),flush=True)
    return o
def invariant(d,n,dt,T):
    # u=(U(y,t),0,Re(c(y,t)*exp(ix))), p spatially constant.
    # U solves heat equation; c_t=-i U c+nu(c_yy-c). This is an invariant class of full 3D NS.
    nu=1/16;lam=(25*d*d+8)/(6*(3*d+2))
    y=2*np.pi*np.arange(n)/n;k=np.fft.fftfreq(n,1/n);keep=abs(k)<n/3
    c=np.fft.fft(lam*(-np.sin(y)-1j*(1+d*np.cos(2*y))),norm='forward')*keep
    def inv(c):return np.fft.ifft(c,norm='forward')
    def rhs(t,c):
        U=lam*np.exp(-nu*t)*np.sin(y)
        return (-1j*np.fft.fft(U*inv(c),norm='forward')-nu*(k*k+1)*c)*keep
    def diag(t,c,E0=None):
        amp=lam*np.exp(-nu*t);v=inv(c);v_y=inv(1j*k*c);v_lap=inv(-(1+k*k)*c)
        A=-v.imag;B=-v.real;Ay=-v_y.imag;By=-v_y.real
        P=.5*float(np.mean(amp*np.cos(y)*(A*By-B*Ay)))
        D=nu*(amp*amp/2+.5*float(np.mean(abs(v_lap)**2)))
        Z=.5*(amp*amp/2+.5*float(np.mean(abs(v)**2+abs(v_y)**2)))
        E=.5*(amp*amp/2+.5*float(np.mean(abs(v)**2)))
        return dict(t=t,Z=Z,P=P,D=D,E=E,tau=(E0-E)/(2*nu) if E0 is not None else 0.,
                    tail_D=float(.5*nu*np.sum(abs((k*k+1)*c)[abs(k)>=.8*(math.ceil(n/3)-1)]**2)/D))
    E0=diag(0.,c)['E'];steps=round(T/dt);dt=T/steps;rows=[]
    for i in range(steps+1):
        t=i*dt;rows.append(diag(t,c,E0))
        if i<steps:
            a=rhs(t,c);b=rhs(t+dt/2,c+dt*a/2);e=rhs(t+dt/2,c+dt*b/2);f=rhs(t+dt,c+dt*e)
            c=(c+dt*(a+2*b+2*e+f)/6)*keep
    x=rows[0];assert abs(x['D']/x['P']-.75)<1e-12
    a=ledger(rows,0.,T)
    return dict(d=d,n=n,dt=dt,T=T,initial_rho=x['D']/x['P'],Z0=x['Z'],Zmax=max(x['Z'] for x in rows),
                max_tail_D=max(x['tail_D'] for x in rows),logZ_error=abs(a['signed_growth']-math.log(rows[-1]['Z']/x['Z'])),
                all=a)
def main():
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);a=p.parse_args()
    tang=exact_root();fresh=[]
    for d in (0.,tang['root_approx'],.5):
        for n,dt in ((64,.005),(128,.0025)):
            o=invariant(d,n,dt,8.);fresh.append(o)
            print('FRESH_INVARIANT '+json.dumps(o,allow_nan=False),flush=True)
    out=[]
    for f in sorted(a.root.glob('capture14-*')):
        if not (f/'summary.json').is_file():continue
        o=replay(f);out.append(o)
        print(json.dumps({**{k:v for k,v in o.items() if k!='records'},'records':[{k:e[k] for k in ('Z_end','critical_growth_fraction','critical_max_episode_clock','critical_max_episode_growth','screen_pass','audit_defect_max','tail_D_max','logZ_error')} for e in o['records']]},allow_nan=False),flush=True)
    assert out
    (a.root/'residence_summary.json').write_text(json.dumps(dict(tangency=tang,fresh=fresh,replays=out),indent=2,allow_nan=False))
    print('Processed',len(out),'CAPTURE14 histories and',len(fresh),'fresh invariant-class integrations.')
if __name__=='__main__':main()
