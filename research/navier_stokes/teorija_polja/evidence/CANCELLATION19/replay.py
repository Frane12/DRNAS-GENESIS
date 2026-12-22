"""CANCELLATION19 archival diagnostics: with signed SELF-BRAKE18 CSVs, no DNS."""
import argparse,csv,json,math
from pathlib import Path
KEYS=('NL','viscous','residual','Gprime')
def roots(a,b,vals):
    out={0.,1.}
    for key,v in vals:
        p=a[key]-v;q=b[key]-v
        if p*q<0:out.add(-p/(q-p))
    return sorted(out)
def interpolate(a,b,x):return {k:p+(b[k]-p)*x for k,p in a.items()}
def piece(a,b,k):return (b['t']-a['t'])*(a[k]+b[k])/2
def bins(x,levels):return sum(x>=v for v in levels)
def analyze(rows):
    assert len(rows)>1 and all(b['t']>a['t'] for a,b in zip(rows,rows[1:]))
    rr=[dict(r,kappa=r['Ppal']/r['Z']) for r in rows]
    Gpeak=max(rows,key=lambda x:x['Ggeo']);tpeak=Gpeak['t']
    out=[];episodes=[];cur=None
    for a,b in zip(rr,rr[1:]):
        knots=roots(a,b,[('H',0.),('B',0.),('t',tpeak)]+[(k,0.) for k in KEYS]+[('kappa',x) for x in (10.,30.,100.,300.)]+[('Z',x) for x in (10.,30.,100.,300.)])
        for x,y in zip(knots,knots[1:]):
            p,q=interpolate(a,b,x),interpolate(a,b,y)
            d={k:piece(p,q,k) for k in KEYS}
            mid=interpolate(a,b,(x+y)/2);active=mid['H']>0
            rec=dict(t0=p['t'],t1=q['t'],active=active,positive_B=mid['B']>0,pre_peak=mid['t']<=tpeak,
                     kappa_bin=bins(mid['kappa'],(10.,30.,100.,300.)),Z_bin=bins(mid['Z'],(10.,30.,100.,300.)),
                     dt=q['t']-p['t'],G0=p['Ggeo'],G1=q['Ggeo'],**d)
            out.append(rec)
            if active:
                if cur is None:cur=[];episodes.append(cur)
                cur.append((p,q,rec))
            else:cur=None
    def totals(items):
        d={k:math.fsum(r[k] for r in items) for k in KEYS}
        ab={k:math.fsum(abs(r[k]) for r in items) for k in KEYS}
        denom=ab['NL']+ab['viscous']
        return dict(duration=math.fsum(r['dt'] for r in items),signed=d,gross=ab,
                    positive_G=math.fsum(max(r['Gprime'],0.) for r in items),
                    positive_viscous=math.fsum(max(r['viscous'],0.) for r in items),
                    negative_NL=math.fsum(max(-r['NL'],0.) for r in items),
                    cancellation=1-abs(d['NL']+d['viscous'])/denom if denom else None,
                    oppose_time=math.fsum(r['dt'] for r in items if r['NL']*r['viscous']<0))
    def ep(a):
        l=a[0][0];r=a[-1][1];pts=[l]+[q for _,q,_ in a];d=totals([z for _,_,z in a])
        buildup=0.;small=0.;rise=0.;cum_max=0.;cum=[]
        for p,q,z in a:
            buildup+=z['Gprime'];small=min(small,buildup);rise=max(rise,buildup-small)
            cum_max=max(cum_max,buildup);cum.append(dict(t=q['t'],net_accumulated=buildup))
        def peak(k,f):
            x=max(pts,key=lambda x:f(x[k]))
            return dict(t=x['t'],value=x[k],boundary=x['t'] in (l['t'],r['t']))
        pk_n=peak('NL',lambda x:-x);pk_v=peak('viscous',lambda x:x)
        right=r['t']==rows[-1]['t'] and r['H']>0
        lag=pk_v['t']-pk_n['t'] if not (right or pk_n['boundary'] or pk_v['boundary']) else None
        return dict(t0=l['t'],t1=r['t'],right_censored=right,delta_G=r['Ggeo']-l['Ggeo'],
                    peak_accumulated_from_start=cum_max,max_positive_excursion=rise,
                    projected_drift_residual=r['Ggeo']-l['Ggeo']-buildup,peak_negative_NL=pk_n,peak_positive_viscous=pk_v,
                    sampled_lag=lag,**d)
    bb=lambda key:{str(i):totals([x for x in out if x['active'] and x[key]==i]) for i in range(5)}
    record=[];level=rr[0]['Z']
    for p,q in zip(rr,rr[1:]):
        while q['Z']>=2*level>p['Z']:
            level*=2;x=(level-p['Z'])/(q['Z']-p['Z'])
            a=interpolate(p,q,x);record.append({k:a[k] for k in ('t','Z','kappa','Ggeo','Gprime','NL','viscous')})
    return dict(T=rr[-1]['t'],n=len(rr),pre_peak=totals([x for x in out if x['active'] and x['pre_peak']]),
                post_peak=totals([x for x in out if x['active'] and not x['pre_peak']]),
                inactive_B_positive=totals([x for x in out if not x['active'] and x['positive_B']]),
                first_hit_doubling=record,kappa_bins=bb('kappa_bin'),Z_bins=bb('Z_bin'),episodes=[ep(a) for a in episodes]),out

def test():
    r=[dict(t=0.,Ppal=12.,Z=1.,Ggeo=1.,B=1.,H=1.,Gprime=0.,NL=-1.,viscous=1.,residual=0.),dict(t=1.,Ppal=12.,Z=1.,Ggeo=1.,B=1.,H=1.,Gprime=0.,NL=-1.,viscous=1.,residual=0.)]
    a,_=analyze(r);e=a['episodes'][0]
    assert e['cancellation']==1 and e['max_positive_excursion']==0 and e['sampled_lag'] is None
    r[1].update(H=-1.,Gprime=2.,NL=1.)
    a,_=analyze(r)
    assert a['episodes'][0]['t1']==.5 and a['inactive_B_positive']['positive_G']==.75

def main():
    p=argparse.ArgumentParser();p.add_argument('--csv',action='append',default=[]);p.add_argument('--out',type=Path)
    a=p.parse_args();test()
    if not a.csv:return
    a.out.mkdir(parents=True,exist_ok=True)
    data={};series={}
    for v in a.csv:
        k,f=v.split('=',1)
        with Path(f).open() as source:r=[{k:float(v) for k,v in x.items()} for x in csv.DictReader(source)]
        data[k],q=analyze(r);series[k]=q
        with (a.out/(k+'-cumulative.csv')).open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=(*q[0],'active_running_NL','active_running_viscous','active_running_Gprime','episode_index','episode_running_NL','episode_running_viscous','episode_running_Gprime'));w.writeheader()
            active={j:0. for j in ('NL','viscous','Gprime')}
            episode=0;was=False;part=dict(active)
            for x in q:
                if x['active'] and not was:
                    episode+=1;part=dict.fromkeys(active,0.)
                for j in active:
                    if x['active']:active[j]+=x[j];part[j]+=x[j]
                was=x['active']
                w.writerow(dict(x,episode_index=episode if was else None,**{'active_running_'+j:v for j,v in active.items()},**{'episode_running_'+j:v if was else None for j,v in part.items()}))
    (a.out/'cancellation19-summary.json').write_text(json.dumps(data,indent=2,allow_nan=False))
    from html import escape
    cols=['#0065bd','#a03622','#168449','#6339ab','#8f6700','#98765a','#106663','#bb2577']
    svg=['<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="650">','<rect width="1000" height="650" fill="white"/>']
    for pane,key in enumerate(('NL','viscous')):
        run={}
        for tag,lst in series.items():
            a0=0.;xy=[(lst[0]['t0'],a0)]
            for r in lst:
                a0+=r[key] if r['active'] else 0.;xy.append((r['t1'],a0))
            run[tag]=xy
        y=155+300*pane;mx=max(abs(z) for r in run.values() for _,z in r) or 1.;T=max(r[-1][0] for r in run.values())
        svg.append(f'<path d="M75 {y}h700" stroke="#333"/><text x="75" y="{y-105}">{key}, accumulated active, full scale ±{mx:.3g}</text>')
        for i,(tag,r) in enumerate(run.items()):
            ps=' '.join(f'{75+700*t/T:.2f},{y-95*z/mx:.2f}' for t,z in r)
            svg.append(f'<polyline points="{ps}" stroke="{cols[i%len(cols)]}" fill="none"/><text x="795" y="{y-80+18*i}" fill="{cols[i%len(cols)]}">{escape(tag)}</text>')
    (a.out/'cancellation19.svg').write_text(''.join(svg)+'</svg>')
if __name__=='__main__':main()
