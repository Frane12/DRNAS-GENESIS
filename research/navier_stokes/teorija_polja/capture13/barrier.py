"""CAPTURE13: critical geometric exposure and full/Galerkin log-rate audit.
Archive replay; sampled quadrature is not a continuum certificate.
"""
import argparse,csv,json,math
from pathlib import Path

def read_rows(folder):
    with (folder/'history.csv').open() as f:
        return [{k:float(v) if v!='' else None for k,v in x.items()} for x in csv.DictReader(f)]

def diagnostic(a,nu):
    z,p,d=a['Z'],a['P'],a['D']
    K=max(p,0.)**4*nu**3/(8*z*z*d**3) if d>0 else 0.
    H=(p-d)/(2*z*z)
    rho=d/p if p>0 else None
    h_exact=4*K/nu**3*rho**3*(1-rho) if rho is not None else None
    active=H>0
    return dict(t=a['t'],tau=a['tau'],Z=z,H=H,K=K,rho=rho,
                dose=K if active else 0.,Hplus=max(H,0.),
                weighted=K*rho**3*(1-rho) if active else 0.,
                efficiency=(256/27)*rho**3*(1-rho) if active else 0.,
                identity_error=abs(h_exact-H) if h_exact is not None else 0.,
                factor_error=abs(K-a['K_eta']))

def window(rows,a,b,nu):
    # Clip piecewise-linear primitive samples at record boundaries and P-D crossings.
    fields=('t','tau','Z','P','D','K_eta')
    def at(x,y,f):
        v={k:x[k]+f*(y[k]-x[k]) for k in fields}
        return v
    def add(x,y):
        dx=y['tau']-x['tau']
        if dx < -1e-10: raise ValueError('energy clock reversed')
        return max(0.,dx)
    total=weighted=hp=0.; active_clock=0.
    for x,y in zip(rows,rows[1:]):
        if y['t']<=a or x['t']>=b: continue
        lo=max(0.,(a-x['t'])/(y['t']-x['t']))
        hi=min(1.,(b-x['t'])/(y['t']-x['t']))
        if hi<=lo: continue
        p,q=at(x,y,lo),at(x,y,hi)
        f0=p['P']-p['D'];f1=q['P']-q['D']
        if f0<=0 and f1<=0: continue
        if f0<0: p=at(p,q,-f0/(f1-f0))
        elif f1<0: q=at(p,q,f0/(f0-f1))
        dp,dq=diagnostic(p,nu),diagnostic(q,nu)
        # use K at zero crossings as one-sided endpoint for the active integral
        dta=add(p,q); active_clock+=dta
        total+=dta*(dp['K']+dq['K'])/2
        weighted+=dta*(dp['weighted']+dq['weighted'])/2
        hp+=dta*(dp['Hplus']+dq['Hplus'])/2
    return dict(dose=total,weighted_dose=weighted,H_positive_integral=hp,active_clock=active_clock,
                weighted_identity_error=abs(hp-4*weighted/nu**3),
                H_upper_slack=27*total/(64*nu**3)-hp,
                normalized_dose=total/nu**3)

def analyze(folder):
    s=json.loads((folder/'summary.json').read_text())
    assert s['capture_version']==12
    rows=read_rows(folder); nu=s['nu']; diag=[diagnostic(a,nu) for a in rows]
    out=dict(capture_version=13,case=s['case'],n=s['n'],nu=nu,seed=s['seed'],Z0=s['Z0'],Zmax=s['Zmax'],
             T=s['T'],status='RESEARCH_ONLY',series={})
    out['exposure']=window(rows,rows[0]['t'],rows[-1]['t'],nu)
    out['max_identity_error']=max(d['identity_error'] for d in diag)
    out['max_factor_error']=max(d['factor_error'] for d in diag)
    assert out['max_identity_error']<1e-8 and out['max_factor_error']<1e-10
    for name,v in s['series'].items():
        rr=[];prefix=0.;r=v['factor'];floor=32*nu**3*math.log(r)/27
        for e in v['records']:
            a,b=e['t_start'],e['t_end']
            w=window(rows,a,b,nu);prefix+=w['dose']
            nodes=[x for x in rows if a<=x['t']<=b and x['C']>0 and x['logK_full'] is not None]
            defects=[]
            for x in nodes:
                pp=4*x['omitted_Pdot']/x['P']
                dd=-3*(x['Ddot_full']-x['Ddot_gal'])/x['D']
                df=x['logK_full']-x['logK_gal']
                defects.append((pp,dd,df,abs(pp+dd-df)))
            w.update(index=e['index'],Z_start=e['Z_start'],Z_end=e['Z_end'],t_start=a,t_end=b,
                     geometric_floor=floor,dose_over_floor=w['dose']/floor,
                     sampled_floor_slack=w['dose']-floor,
                     cumulative_dose=prefix,gate=e['geometry_gate_pass'],projection_fraction=e['projection_fraction'],
                     nodes=len(nodes),full_growth=sum(x['logK_full']>0 for x in nodes),
                     gal_growth=sum(x['logK_gal']>0 for x in nodes),
                     sign_mismatch=sum(x['logK_full']*x['logK_gal']<0 for x in nodes),
                     max_log_defect=max([0.]+[abs(d[2]) for d in defects]),
                     max_Pdot_log_defect=max([0.]+[abs(d[0]) for d in defects]),
                     max_Ddot_log_defect=max([0.]+[abs(d[1]) for d in defects]),
                     max_defect_identity_error=max([0.]+[d[3] for d in defects]))
            rr.append(w)
        out['series'][name]=dict(count=len(rr),records=rr,gate_pass=sum(e['gate'] for e in rr),
                    sampled_floor_violations=sum(e['sampled_floor_slack'] < -1e-4*floor for e in rr),
                    sign_mismatch=sum(e['sign_mismatch'] for e in rr))
    out['late_thresholds']=[]
    for f in (1,2,4,8,16):
        nodes=[(a,d) for a,d in zip(rows,diag) if a['Z']>=f*s['Z0'] and d['H']>0]
        if not nodes:continue
        out['late_thresholds'].append(dict(factor=f,count=len(nodes),Kmax=max(d['K'] for a,d in nodes),
              rho_min=min(d['rho'] for a,d in nodes),rho_max=max(d['rho'] for a,d in nodes),
              efficiency_max=max(d['efficiency'] for a,d in nodes),
              full_growth=sum(a['logK_full'] is not None and a['logK_full']>0 for a,d in nodes),
              gal_growth=sum(a['logK_gal'] is not None and a['logK_gal']>0 for a,d in nodes)))
    (folder/'geometric_barrier.json').write_text(json.dumps(out,indent=2,allow_nan=False))
    return out

def selftest():
    from fractions import Fraction as F
    for i in range(1,1000):
        z=F(3,2); p=F(5,2); nu=F(1,50);rho=F(i,1000);d=rho*p
        K=p**4*nu**3/(8*z*z*d**3); H=(p-d)/(2*z*z)
        assert H==4*K/nu**3*rho**3*(1-rho)
        assert rho**3*(1-rho)<=F(27,256)
    print('Exact rational identity and optimum PASS')
def main():
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);a=p.parse_args()
    selftest(); outputs=[]
    for f in sorted(a.root.glob('capture12-*')):
        if (f/'summary.json').exists() and (f/'history.csv').exists():
            o=analyze(f);outputs.append(o)
            print(json.dumps({**{k:v for k,v in o.items() if k!='series'},'doubling':o['series']['doubling'],
                 'quarter_octave':{k:v for k,v in o['series']['quarter_octave'].items() if k!='records'}}),flush=True)
    assert outputs
    (a.root/'barrier_summary.json').write_text(json.dumps(outputs,indent=2,allow_nan=False))
    print('Processed',len(outputs),'CAPTURE12 histories; sampled not certified.')
if __name__=='__main__':main()
