"""CAPTURE15: dose-weighted rho= D/P optimum, archive replay only.
Piecewise-linear primitive reconstruction and trapezoidal quadrature.
All physical interpretations require spatial/temporal convergence.
"""
import argparse,csv,json,math
from pathlib import Path
KEYS=('t','tau','Z','P','D','tail_D')
def at(a,b,f):
    return {k:a[k]+f*(b[k]-a[k]) for k in KEYS}
def node(x,nu):
    z,p,d=x['Z'],x['P'],x['D']
    if min(z,p,d)<=0:raise ValueError('invalid active node')
    rho=d/p
    K=p**4*nu**3/(8*z*z*d**3)
    eff=(256/27)*rho**3*(1-rho)
    gap=(4*rho-3)**2*(16*rho*rho+8*rho+3)/27
    assert abs(1-eff-gap)<1e-10
    return dict(K=K,H=max((p-d)/(2*z*z),0.),eff=eff,rho=rho,gap=gap)
def measure(rows,t0,t1,nu):
    sums={k:0. for k in ('dose','H','efficient_dose','deficit_dose','rho_dose','rho_variance_opt','clock','near_dose','tail_dose')}
    rmin=1.;rmax=0.;steps=0
    for a,b in zip(rows,rows[1:]):
        if b['t']<=t0 or a['t']>=t1:continue
        lo=max(0.,(t0-a['t'])/(b['t']-a['t']));hi=min(1.,(t1-a['t'])/(b['t']-a['t']))
        if hi<=lo:continue
        p,q=at(a,b,lo),at(a,b,hi)
        x,y=p['P']-p['D'],q['P']-q['D']
        if x<=0 and y<=0:continue
        if x<0:p=at(p,q,-x/(y-x))
        elif y<0:q=at(p,q,x/(x-y))
        d=q['tau']-p['tau']; assert d>=-1e-10
        d=max(d,0.)
        u,v=node(p,nu),node(q,nu)
        rmin=min(rmin,u['rho'],v['rho']);rmax=max(rmax,u['rho'],v['rho']);steps+=1
        for w,z in ((u,p),(v,q)):
            k=w['K'];rho=w['rho'];h=d/2
            sums['dose']+=h*k;sums['H']+=h*w['H']
            sums['efficient_dose']+=h*k*w['eff'];sums['deficit_dose']+=h*k*w['gap']
            sums['rho_dose']+=h*k*rho;sums['rho_variance_opt']+=h*k*(rho-.75)**2
            sums['near_dose']+=h*k*(abs(rho-.75)<=.05)
            sums['tail_dose']+=h*k*z['tail_D']
        sums['clock']+=d
    D=sums['dose']
    out=dict(**sums,active_segments=steps,rho_min=rmin if steps else None,rho_max=rmax if steps else None)
    if D>0:
        eff=sums['efficient_dose']/D; var=sums['rho_variance_opt']/D
        out.update(efficiency=eff,rho_mean=sums['rho_dose']/D,rho_rms_from_opt=math.sqrt(var),
                   rho_rms_upper=math.sqrt(max(0.,9/16*(1-eff))),
                   near_opt_dose_fraction=sums['near_dose']/D,
                   dose_weighted_tail_D=sums['tail_dose']/D,
                   identity_error=abs(sums['H']-27*sums['efficient_dose']/(64*nu**3)),
                   deficit_identity_error=abs(D-sums['efficient_dose']-sums['deficit_dose']))
        assert var<=9/16*(1-eff)+1e-10
    return out
def analyze(f):
    s=json.loads((f/'summary.json').read_text());assert s['capture_version']==14
    with (f/'history.csv').open() as h:
        rows=[{k:float(x[k]) for k in KEYS} for x in csv.DictReader(h)]
    nu=s['nu'];series={}
    for name,b in s['series'].items():
        rr=[];floor=32*nu**3*math.log(b['factor'])/27
        for e in b['records']:
            w=measure(rows,e['t_start'],e['t_end'],nu)
            ratio=w['dose']/floor
            w.update(index=e['index'],Z_end=e['Z_end'],dose_over_floor=ratio,
                     efficiency_lower_from_record=1/ratio if ratio else None,
                     signed_log_error=e['log_error'],screen_pass=e['screen_pass'],
                     tail_D_max=e['tail_D_max'],audit_defect_max=e['audit_defect_max'])
            rr.append(w)
        series[name]=rr
    o=dict(capture_version=15,case=s['case'],n=s['n'],nu=nu,seed=s['seed'],dt=s['dt'],T=s['T'],
           Zmax=s['Zmax'],exposure=measure(rows,rows[0]['t'],rows[-1]['t'],nu),series=series,status='SAMPLED_NOT_CERTIFIED')
    (f/'rho_optimum.json').write_text(json.dumps(o,indent=2,allow_nan=False))
    return o
def selftest():
    from fractions import Fraction as F
    for i in range(1001):
        x=F(i,1000);e=F(256,27)*x**3*(1-x)
        assert 1-e==(4*x-3)**2*(16*x*x+8*x+3)/27
        assert (x-F(3,4))**2<=F(9,16)*(1-e)
    print('Exact factorization and RMS inequality PASS')
def main():
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);a=p.parse_args();selftest();out=[]
    for f in sorted(a.root.glob('capture14-*')):
        if not (f/'history.csv').is_file() or not (f/'summary.json').is_file():continue
        o=analyze(f);out.append(o)
        keys=('Z_end','dose_over_floor','efficiency','rho_mean','rho_rms_from_opt','rho_rms_upper','near_opt_dose_fraction','screen_pass','audit_defect_max','tail_D_max','identity_error')
        print(json.dumps({**{k:v for k,v in o.items() if k not in ('series','exposure')},'series':{k:[{x:e.get(x) for x in keys} for e in v] for k,v in o['series'].items()}}),flush=True)
    assert out
    (a.root/'rho_summary.json').write_text(json.dumps(out,indent=2,allow_nan=False))
    print('Processed',len(out),'available CAPTURE14 histories (snapshot).')
if __name__=='__main__':main()
