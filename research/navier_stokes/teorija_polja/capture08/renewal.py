"""CAPTURE08: exact renewal identity, sampled first-hit diagnostics, no new DNS."""
import argparse,csv,json,math
from pathlib import Path

def analyze(rows,r):
    # Piecewise linear P and tau, log-linear Z. No claim about unsampled excursions.
    keys=('t','tau','Z','P','J','H','U')
    def at(a,b,f):
        v={k:a[k]+f*(b[k]-a[k]) for k in keys}
        v['Z']=math.exp(math.log(a['Z'])+f*math.log(b['Z']/a['Z']))
        v['J']=v['P']/(2*v['Z']**2)
        return v
    start={k:rows[0][k] for k in keys}
    start['J']=start['P']/(2*start['Z']**2)
    target=start['Z']*r
    points=[start]; records=[]
    def finish(end):
        nonlocal points,start,target
        denom=2*end['Z']**2
        changes=[b['P']-a['P'] for a,b in zip(points,points[1:])]
        S=sum(max(x,0.) for x in changes)/denom
        neg=sum(max(-x,0.) for x in changes)/denom
        signed=(end['P']-start['P'])/denom
        inherited=start['J']/r**2
        # Independent sampled U quadrature with the Z^2 integrating factor.
        Uquad=sum((b['tau']-a['tau'])*((a['Z']/end['Z'])**2*a['U']+(b['Z']/end['Z'])**2*b['U'])/2 for a,b in zip(points,points[1:]))
        # Last crossing from below the lower record, final corridor Z >= Z_start.
        k=0
        for i in range(len(points)-1):
            if points[i]['Z']<start['Z']<=points[i+1]['Z']: k=i
        if k:
            a,b=points[k],points[k+1]
            f=math.log(start['Z']/a['Z'])/math.log(b['Z']/a['Z'])
            corridor_tau=a['tau']+f*(b['tau']-a['tau'])
        else: corridor_tau=start['tau']
        M=max(start['J'],0.)+r*r*S
        lower=math.log(r)/(2*M) if M>0 else None
        dtau=end['tau']-start['tau']
        e=dict(index=len(records),Z_start=start['Z'],Z_end=end['Z'],t_start=start['t'],t_end=end['t'],
               J_start=start['J'],J_end=end['J'],inherited=inherited,renewal_signed=signed,
               renewal_positive=S,renewal_negative=neg,renewal_quadrature=Uquad,
               renewal_quadrature_error=abs(signed-Uquad),renewal_balance_error=abs(end['J']-inherited-signed),
               corridor_M=M,clock=dtau,corridor_clock=end['tau']-corridor_tau,
               corridor_clock_lower_sampled=lower,clock_slack=(end['tau']-corridor_tau-lower if lower is not None else None),
               renewal_ratio=(S/records[-1]['renewal_positive'] if records and records[-1]['renewal_positive']>0 else None))
        records.append(e)
    for a,b in zip(rows,rows[1:]):
        if b['Z']>a['Z']:
            while a['Z']<target<=b['Z']:
                f=math.log(target/a['Z'])/math.log(b['Z']/a['Z'])
                end=at(a,b,f); end['Z']=target; end['J']=end['P']/(2*target**2)
                points.append(end); finish(end)
                start=end; points=[end]; target*=r
        points.append({k:b[k] for k in keys})
    return dict(factor=r,count=len(records),records=records,
                positive_renewal_sum=sum(e['renewal_positive'] for e in records),
                max_quadrature_error=max([0.]+[e['renewal_quadrature_error'] for e in records]),
                max_identity_error=max([0.]+[e['renewal_balance_error'] for e in records]),
                clock_lower_sum=sum(e['corridor_clock_lower_sampled'] or 0. for e in records),
                status='SAMPLED_NOT_CERTIFIED')
def main():
    p=argparse.ArgumentParser();p.add_argument('folder',type=Path);a=p.parse_args()
    with (a.folder/'history.csv').open() as f: rows=[{k:float(v) for k,v in x.items()} for x in csv.DictReader(f)]
    s=json.loads((a.folder/'summary.json').read_text())
    out=dict(capture_version=8,case=s['case'],n=s['n'],nu=s['nu'],seed=s['seed'],amplitude=s.get('amplitude',1.),status='RESEARCH_ONLY',series={k:analyze(rows,r) for k,r in [('doubling',2.),('sqrt2',math.sqrt(2.)),('quarter_octave',2.**.25)]})
    (a.folder/'renewal.json').write_text(json.dumps(out,indent=2,allow_nan=False))
    print(json.dumps({**{k:v for k,v in out.items() if k!='series'},'series':{k:{'count':v['count'],'positive':[e['renewal_positive'] for e in v['records']],'signed':[e['renewal_signed'] for e in v['records']],'J_end':[e['J_end'] for e in v['records']],'inherited':[e['inherited'] for e in v['records']],'clock_lower_sum':v['clock_lower_sum'],'max_quadrature_error':v['max_quadrature_error'],'max_identity_error':v['max_identity_error']} for k,v in out['series'].items()}}),flush=True)
if __name__=='__main__':main()
