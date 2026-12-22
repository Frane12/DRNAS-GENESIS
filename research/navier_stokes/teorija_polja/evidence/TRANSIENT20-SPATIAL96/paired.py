"""Independent replay of the successful TG64 TRANSIENT20 pair, no solver."""
import argparse,csv,hashlib,importlib.util,io,json,math,zipfile
from pathlib import Path
HERE=Path(__file__).resolve().parent
def mod(name,path):
    spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
S18=mod('self18',HERE.parent/'SELF-BRAKE18/replay.py')
C19=mod('cancel19',HERE.parent/'CANCELLATION19/replay.py')
SPECS={
    'base':(17568569592,'91ca188af03359f711ac794c003314f9d87c5c25bcf5008db17dab89eefe9e83',1200,1),
    'half':(17574616993,'9b6e73eb20f944e88e2505335ce618a4ee2e0224a758ce2e77836068eb4787f8',2400,2)}
def digest_zip(b,tag):
    aid,sha,steps,stride=SPECS[tag]
    assert hashlib.sha256(b).hexdigest()==sha
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert z.testzip() is None
        def read(s):
            hits=[n for n in z.namelist() if n.endswith(s)]
            assert len(hits)==1,(s,hits)
            return z.read(hits[0])
        spec=json.loads(read('dns/spec.json'))
        assert spec==dict(case='tg',n=64,steps=steps,T=3,nu='1/100',amplitude=2)
        samples=[json.loads(l) for l in read('dns/stream.jsonl').splitlines()]
        scales=[json.loads(l) for l in read('dns/scale_stream.jsonl').splitlines()]
        assert len(samples)==len(scales)==steps+1 and samples[-1]['t']==3
        assert all(abs(q['t']-r['t'])<1e-13 for q,r in zip(samples,scales))
        ref=json.loads(read('transient-summary.json'))
        meta=dict(artifact=aid,sha256=sha,run=51106245630,old_prefix=ref.get('old_prefix'),spec=spec)
        arr=[dict(S18.budget(r,.01),tau=r['tau'],E=r['E'],omega_max=r['omega_max'],tail_scale=scales[i]['tail_Z'],
                  Bprime=r['Pdot'],Dprime=r['Ddot'],Hnative=r['H'],prod=r['P'],diss=r['D'],
                  **{'raw_'+k:r[k] for k in ('Ddot_stretch','Ddot_transport','Ddot_visc')},
                  **{'raw_'+k:2*r['Z']**3*r[k] for k in ('U_stretch','U_deform','U_transport','U_pressure','U_visc')}) for i,r in enumerate(samples)]
    return arr,stride,meta
def slice_t(rows,l,r):
    def at(t):
        import bisect
        i=bisect.bisect_left([x['t'] for x in rows],t)
        if i==0:return rows[0]
        if i==len(rows):return rows[-1]
        a,b=rows[i-1:i+1]
        return C19.interpolate(a,b,(t-a['t'])/(b['t']-a['t']))
    return [at(l)]+[p for p in rows if l<p['t']<r]+[at(r)]
def trap(rr,fun):
    return math.fsum((b['t']-a['t'])*(fun(a)+fun(b))/2 for a,b in zip(rr,rr[1:]))
def peak(rr,k):
    i=max(range(len(rr)),key=lambda i:rr[i][k])
    return dict(t=rr[i]['t'],value=rr[i][k],boundary=i in (0,len(rr)-1))
def jplus(rows):
    out=[]
    for a,b in zip(rows,rows[1:]):
        p=a['H']/a['Z']**2;q=b['H']/b['Z']**2
        if max(p,q)<=0:continue
        l=-p/(q-p) if p<0 else 0.;h=-p/(q-p) if q<0 else 1.
        out.append((b['t']-a['t'])*(h-l)*sum(w*max(0,p+(q-p)*x)**2*(a['Z']+(b['Z']-a['Z'])*x) for w,x in ((1,l),(4,(l+h)/2),(1,h)))/6)
    return math.fsum(out)
def summarize(rr):
    s,trace=C19.analyze(rr);e=s['episodes'];t0=rr[0]['t'];t1=rr[-1]['t']
    assert e
    windows={'before_first_onset':(t0,e[0]['t0']),'first_active':(e[0]['t0'],e[0]['t1']),'after_first_close':(e[0]['t1'],t1)}
    report=dict(samples=len(rr),T=t1,peaks={k:peak(rr,k) for k in ('Ggeo','B','Z','Ppal','omega_max','Gprime')},
        max_tail=max(x['tail'] for x in rr),max_scale_tail=max(x['tail_scale'] for x in rr),
        Jplus=jplus(rr),positive_episodes=len(e),reactivations=len(e)-1,
        active_right_censored=e[-1]['right_censored'],intervals={},records=s['first_hit_doubling'])
    for k,(l,r) in windows.items():
        if r-l<=1e-14:continue
        cut=slice_t(rr,l,r)
        out=dict(t0=l,t1=r,delta_G=cut[-1]['Ggeo']-cut[0]['Ggeo'],clock=cut[-1]['tau']-cut[0]['tau'],peak_G=peak(cut,'Ggeo'))
        out['signed']={v:trap(cut,lambda x:x[v]) for v in ('Gprime','NL','viscous','residual')}
        out['positive_Gprime']=math.fsum(S18.clipped(a,b,'Gprime',False,True) for a,b in zip(cut,cut[1:]))
        out['max_positive_excursion']=s['episodes'][0]['max_positive_excursion'] if k=='first_active' else None
        out['pressure']=trap(cut,lambda x:x['U_pressure'])
        out['deformation']=trap(cut,lambda x:x['U_deform'])
        report['intervals'][k]=out
    report['episode_components']=[]
    for event in e:
        cut=slice_t(rr,event['t0'],event['t1'])
        keys=('NL','viscous','residual','Gprime','U_stretch','U_deform','U_transport','U_pressure','U_visc','Ddot_stretch','Ddot_transport','Ddot_visc','Bprime_projection_or_residual','D_projection_or_residual','Z_production','Z_viscous')
        parts={key:trap(cut,lambda x:x[key]) for key in keys}
        report['episode_components'].append(dict(t0=event['t0'],t1=event['t1'],clock=cut[-1]['tau']-cut[0]['tau'],right_censored=event['right_censored'],parts=parts,peak_G=peak(cut,'Ggeo'),peak_positive_J_rate=peak([dict(x,Jrate=max(x['H'],0)**2/x['Z']**3) for x in cut],'Jrate'),delta_G=cut[-1]['Ggeo']-cut[0]['Ggeo']))
    if len(e)>=2:
        t_B=report['peaks']['B']['t'];close=e[1]['t1']
        if e[1]['t0']<=t_B<close:
            a=slice_t(rr,t_B,close)
            keys=('Bprime','Dprime','raw_U_stretch','raw_U_deform','raw_U_transport','raw_U_pressure','raw_U_visc','raw_Ddot_stretch','raw_Ddot_transport','raw_Ddot_visc')
            parts={k:trap(a,lambda x:x[k]) for k in keys}
            parts['Bprime_residual']=parts['Bprime']-sum(parts[k] for k in keys if k.startswith('raw_U_'))
            parts['Dprime_residual']=parts['Dprime']-sum(parts[k] for k in keys if k.startswith('raw_Ddot_'))
            report['second_wave_closing_slice']=dict(t0=t_B,t1=close,clock=a[-1]['tau']-a[0]['tau'],B0=a[0]['prod'],B1=a[-1]['prod'],D0=a[0]['diss'],D1=a[-1]['diss'],
                delta_H=(a[-1]['prod']-a[-1]['diss'])-(a[0]['prod']-a[0]['diss']),delta_G=a[-1]['Ggeo']-a[0]['Ggeo'],parts=parts)
    return report,trace
def compare(base,half):
    assert len(base)==len(half) and max(abs(r['t']-q['t']) for r,q in zip(base,half))<1e-12
    assert all(abs(base[0][k]-half[0][k])<1e-12 for k in ('E','Z','B','Ppal'))
    return {k:max(abs(a[k]-b[k]) for a,b in zip(base,half)) for k in ('Ggeo','Gprime','NL','viscous','Z','B','Ppal','E','tail')}
def main():
    p=argparse.ArgumentParser();p.add_argument('--base',type=Path,required=True);p.add_argument('--half',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    base,_,m=digest_zip(a.base.read_bytes(),'base');half,stride,n=digest_zip(a.half.read_bytes(),'half')
    half_s=half[::stride]
    stats={};a.out.mkdir(parents=True,exist_ok=True)
    for k,r in [('base',base),('half_common',half_s),('half_native',half)]:
        stats[k],data=summarize(r)
        with (a.out/(k+'.csv')).open('w',newline='') as f:w=csv.DictWriter(f, fieldnames=data[0]);w.writeheader();w.writerows(data)
    out=dict(artifacts=[m,n],matched_max_absolute=compare(base,half_s),**stats)
    (a.out/'paired-summary.json').write_text(json.dumps(out,indent=2,allow_nan=False))
if __name__=='__main__':main()
