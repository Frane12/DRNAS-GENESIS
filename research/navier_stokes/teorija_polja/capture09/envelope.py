"""CAPTURE09: production envelope, cumulative renewal, signed source replay."""
import argparse,csv,json,math
from pathlib import Path

KEYS=('t','tau','Z','P','D','J','U','U_stretch','U_transport','U_deform','U_pressure','U_visc')
PARTS=('U_stretch','U_transport','U_deform','U_pressure','U_visc')

def interpolate(a,b,f):
    x={k:a[k]+f*(b[k]-a[k]) for k in KEYS}
    x['Z']=math.exp(math.log(a['Z'])+f*math.log(b['Z']/a['Z']))
    x['J']=x['P']/(2*x['Z']**2)
    return x

def analyze(rows,r):
    start={k:rows[0][k] for k in KEYS}
    points=[start]; target=r*start['Z']; records=[]
    def finish(end):
        denom=2*end['Z']**2
        changes=[b['P']-a['P'] for a,b in zip(points,points[1:])]
        S=sum(max(x,0.) for x in changes)/denom
        neg=sum(max(-x,0.) for x in changes)/denom
        M=max(max(p['P'],0.) for p in points)/denom
        Mnet=max(max(p['P']-p['D'],0.) for p in points)/denom
        env=max(start['P'],0.)/denom+S
        dtau=end['tau']-start['tau']
        def trap(fn):
            return sum((b['tau']-a['tau'])*(fn(a)+fn(b))/2 for a,b in zip(points,points[1:]))
        prod=trap(lambda p:p['P']/denom); loss=trap(lambda p:p['D']/denom)
        Uq=trap(lambda p:p['U']*(p['Z']/end['Z'])**2)
        contrib={k:trap(lambda p,k=k:p[k]*(p['Z']/end['Z'])**2) for k in PARTS}
        exact=(1-r**-2)/4
        signed=(end['P']-start['P'])/denom
        if M<=0 or Mnet<=0: raise ValueError('sampled positive crossing has zero production envelope')
        e=dict(index=len(records),Z_start=start['Z'],Z_end=end['Z'],t_start=start['t'],t_end=end['t'],clock=dtau,
               M=M,M_net=Mnet,renewal_positive=S,renewal_negative=neg,renewal_signed=signed,
               renewal_envelope=env,renewal_envelope_slack=env-M,
               inherited=start['P']/denom,J_end=end['P']/denom,
               clock_lower_M=exact/M,clock_lower_Mnet=exact/Mnet,clock_lower_renewal=exact/env,
               clock_slack_M=dtau-exact/M,clock_slack_Mnet=dtau-exact/Mnet,
               normalized_production=prod,normalized_dissipation=loss,net_clock_identity=exact,
               clock_ledger_error=abs(prod-loss-exact),weighted_U=Uq,weighted_source_parts=contrib,
               weighted_renewal_quadrature_error=abs(Uq-signed),
               weighted_source_split_error=abs(Uq-sum(contrib.values())),
               renewal_identity_error=abs(end['P']/denom-start['P']/denom-signed),
               M_ratio=M/records[-1]['M'] if records else None)
        records.append(e)
    for a,b in zip(rows,rows[1:]):
        if b['Z']>a['Z']:
            while a['Z']<target<=b['Z']:
                f=math.log(target/a['Z'])/math.log(b['Z']/a['Z'])
                end=interpolate(a,b,f);end['Z']=target;end['J']=end['P']/(2*target**2)
                points.append(end);finish(end);start=end;points=[end];target*=r
        points.append({k:b[k] for k in KEYS})
    prefix=[];sumM=sumS=inv=clock=0.
    for i,e in enumerate(records,1):
        sumM+=e['M'];sumS+=e['renewal_positive'];inv+=1/e['M'];clock+=e['clock']
        prefix.append(dict(m=i,sum_M=sumM,sum_S=sumS,K_M_sample=sumM/i**2,K_S_sample=sumS/i**2,
                           reciprocal_M=inv,clock=clock,clock_lower=(1-r**-2)*inv/4))
    return dict(factor=r,count=len(records),records=records,prefix=prefix,
                max_clock_ledger_error=max([0.]+[e['clock_ledger_error'] for e in records]),
                max_weighted_renewal_error=max([0.]+[e['weighted_renewal_quadrature_error'] for e in records]),
                max_weighted_split_error=max([0.]+[e['weighted_source_split_error'] for e in records]),
                min_clock_slack_M=min([e['clock_slack_M'] for e in records],default=None),
                min_envelope_slack=min([e['renewal_envelope_slack'] for e in records],default=None),
                status='SAMPLED_NOT_CERTIFIED')
def selftest():
    # Synthetic scalar exact ledger, not an NS solution: Z=exp(2 h tau), H=h,
    # P=2 h Z^2, D=0, J=h, U=4h^2. First hit at tau=log(r)/(2h).
    h=.2; rows=[]
    for i in range(2001):
        tau=i*.002; z=math.exp(2*h*tau)
        x=dict(t=tau,tau=tau,Z=z,P=2*h*z*z,D=0.,J=h,U=4*h*h,
               U_stretch=4*h*h,U_transport=0.,U_deform=0.,U_pressure=0.,U_visc=0.)
        rows.append(x)
    s=analyze(rows,2.)
    assert s['count']==2
    for e in s['records']:
        assert abs(e['M']-h)<2e-7
        assert e['clock_slack_M']>0
        assert abs(e['renewal_positive']-h*.75)<2e-7
        assert e['clock_ledger_error']<2e-7
        assert e['weighted_source_split_error']<1e-12
    print('Synthetic scalar ledger PASS (not DNS)')
def main():
    p=argparse.ArgumentParser();p.add_argument('folder',type=Path,nargs='?');p.add_argument('--selftest',action='store_true');a=p.parse_args()
    if a.selftest: selftest(); return
    with (a.folder/'history.csv').open() as f: rows=[{k:float(v) for k,v in x.items()} for x in csv.DictReader(f)]
    s=json.loads((a.folder/'summary.json').read_text())
    out=dict(capture_version=9,case=s['case'],n=s['n'],nu=s['nu'],seed=s['seed'],amplitude=s.get('amplitude',1.),status='RESEARCH_ONLY',
             series={k:analyze(rows,r) for k,r in [('doubling',2.),('sqrt2',math.sqrt(2.)),('quarter_octave',2.**.25)]})
    (a.folder/'envelope.json').write_text(json.dumps(out,indent=2,allow_nan=False))
    print(json.dumps({**{k:v for k,v in out.items() if k!='series'},'series':{k:{
        'count':v['count'],'M':[e['M'] for e in v['records']],'S':[e['renewal_positive'] for e in v['records']],
        'M_ratios':[e['M_ratio'] for e in v['records']],
        'clock':[e['clock'] for e in v['records']],'clock_lower':[e['clock_lower_M'] for e in v['records']],
        'net_clock_lower':[e['clock_lower_Mnet'] for e in v['records']],
        'weighted_parts':[e['weighted_source_parts'] for e in v['records']],
        'K_M':[e['K_M_sample'] for e in v['prefix']],
        'clock_err':v['max_clock_ledger_error'],'renewal_err':v['max_weighted_renewal_error'],
        'split_err':v['max_weighted_split_error'],'min_envelope_slack':v['min_envelope_slack'],
        'min_clock_slack':v['min_clock_slack_M']} for k,v in out['series'].items()}}),flush=True)
if __name__=='__main__':main()
