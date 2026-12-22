"""REFEEDING24: archive-only signed/positive Riccati budget replay."""
import argparse, csv, hashlib, io, json, math, sys, zipfile
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'CUMULATIVE-BRAKE22'))
from replay import row, study, split_roots, test
EPS=(.25,.5,1.)
def load(data,meta):
    assert hashlib.sha256(data).hexdigest()==meta['sha256']
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        assert z.testzip() is None
        def get(name):
            paths=[s for s in z.namelist() if s.endswith('/'+name)]
            assert len(paths)==1
            return z.read(paths[0])
        from fractions import Fraction
        spec=json.loads(get('spec.json'));nu=float(Fraction(spec['nu']))
        return [row(json.loads(x),nu) for x in get('stream.jsonl').splitlines()],spec
def replay(rows):
    basic,_,_=study(rows)
    accum={e:0. for e in EPS};ceps=dict(accum);plus=dict(accum)
    positive={'frontier':0.,'below_record_active':0.,'inactive':0.}; exc=[]
    def same(p,q):return abs(p-q)<1e-12
    record=rows[0]['Z']
    for p,q in zip(rows,rows[1:]):
        h=q['t']-p['t']
        p0,p1=p['F'],q['F']; a0,a1=p['A'],q['A']
        def get(k,x):return p[k]+x*(q[k]-p[k])
        def t(x):return get('t',x)
        def integrate(f,l,u):
            return h*(u-l)*(f(l)*get('Z',l)+4*f((l+u)/2)*get('Z',(l+u)/2)+f(u)*get('Z',u))/6
        cuts={0.,1.}
        if p0*p1<0: cuts.add(p0/(p0-p1))
        if q['Z']>record>p['Z']: cuts.add((record-p['Z'])/(q['Z']-p['Z']))
        cuts=sorted(cuts)
        for l,u in zip(cuts,cuts[1:]):
            mid=(l+u)/2
            active=get('F',mid)>0
            kind=('frontier' if q['Z']>p['Z'] and get('Z',mid)>=record else 'below_record_active') if active else 'inactive'
            g=lambda x:get('A',x)-2*get('F',x)**2
            knots=split_roots(p0,p1,a0,a1,2.,l,u)
            for x,y in zip(knots,knots[1:]):
                if g((x+y)/2)<=0:continue
                v=integrate(g,x,y); clock=integrate(lambda _:1.,x,y);peak=max(g(x),g(y))
                positive[kind]+=v
                if exc and exc[-1]['kind']==kind and same(exc[-1]['t1'],t(x)):
                    e=exc[-1];e['t1']=t(y);e['clock']+=clock;e['dose']+=v;e['peak_Ftau']=max(peak,e['peak_Ftau']);e['max_F']=max(e['max_F'],get('F',x),get('F',y))
                else: exc.append(dict(kind=kind,t0=t(x),t1=t(y),clock=clock,dose=v,peak_Ftau=peak,max_F=max(get('F',x),get('F',y))))
            if active:
                for e in EPS:
                    f=lambda x:get('A',x)-(2-e)*get('F',x)**2
                    knots=split_roots(p0,p1,a0,a1,2-e,l,u)
                    for x,y in zip(knots,knots[1:]):
                        v=integrate(f,x,y);accum[e]+=v;ceps[e]=max(ceps[e],accum[e]);plus[e]+=max(v,0.)
        record=max(record,q['Z'])
    for e in exc:
        e['duration']=e['t1']-e['t0'];e['left_censored']=same(e['t0'],rows[0]['t']);e['right_censored']=same(e['t1'],rows[-1]['t'])
    pv=positive['frontier']+positive['below_record_active']
    assert math.isclose(pv,basic['active']['positive_residual_2.0'],abs_tol=1e-10)
    assert math.isclose(positive['inactive'],basic['inactive_positive_Ftau'],abs_tol=1e-10)
    for e in EPS:
        assert math.isclose(accum[e],basic['active']['partial_net']+e*basic['active']['Jplus'],abs_tol=1e-10)
    return dict(t0=rows[0]['t'],T=basic['T'],n=basic['n'],max_tail=basic['max_tail'],
                Jplus=basic['active']['Jplus'],signed_active_Ftau=basic['active']['partial_net'],
                active_F_endpoint_increment=basic['active']['endpoint_F_increment'],active_positive_variation=pv,
                positive_Ftau_by_phase=positive,C_epsilon=ceps,signed_excess_endpoint=accum,positive_excess_total=plus,
                actual_F_positive_term_left=max(rows[0]['F'],0.),actual_F_positive_term_right=max(rows[-1]['F'],0.),
                budget_identity_residual=basic['active']['identity_residual'],
                waves=[{k:w[k] for k in ('t0','t1','clock','right_censored','Jplus','positive_residual_2.0','partial_net','positive_excursion')} for w in basic['waves']],
                recharge=exc)
def main():
    p=argparse.ArgumentParser();p.add_argument('--manifest',type=Path);p.add_argument('--zip',action='append',default=[])
    a=p.parse_args();test()
    if not a.zip:return
    m=json.loads(a.manifest.read_text())
    output={}
    for s in a.zip:
        k,f=s.split('=',1);rows,spec=load(Path(f).read_bytes(),m[k]);stride=m[k].get('stride',1)
        assert stride>=1 and (len(rows)-1)%stride==0
        output[k]={'source':m[k],'spec':spec,'native':replay(rows),'common':replay(rows[::stride])}
    print(json.dumps(output,indent=2,allow_nan=False))
if __name__=='__main__':main()
