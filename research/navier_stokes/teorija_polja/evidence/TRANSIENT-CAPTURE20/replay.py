"""TRANSIENT-CAPTURE20: verified archive replay and same-flow timing adapter."""
import argparse,csv,hashlib,importlib.util,io,json,math,zipfile
from pathlib import Path
from fractions import Fraction
HERE=Path(__file__).resolve().parent
def getmod(name,path):
    spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
S18=getmod('self18',HERE.parent/'SELF-BRAKE18/replay.py')
C19=getmod('cancellation19',HERE.parent/'CANCELLATION19/replay.py')
IDS={
'tg64':(17551815994,'2ee19acaf35cbdc6e41d0901a19bb4c3e98a0c7e139629c67634c4e3512a0a79'),
'random17_64':(17550953270,'74ae64112e349d1195cfed442902a21350707b88b11820cd835986fd9b0e13b2'),
'random2008':(17550876930,'5fb640d4358d762c8e6648b8d4024481df9bf592196b033aa18c6352930bd1a0'),
'recovery':(17549139889,'38f0c431c203c3a3522640ee51735e55e2406f18f2fc858ebfa6533b7670937c')}
def archive(path,tag):
    b=path.read_bytes();assert hashlib.sha256(b).hexdigest()==IDS[tag][1],(tag,hashlib.sha256(b).hexdigest(),IDS[tag][1])
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert z.testzip() is None
        return json.loads(z.read('dns/spec.json')),[json.loads(l) for l in z.open('dns/stream.jsonl')]
def stream(path):
    spec=json.loads((path/'spec.json').read_text())
    lines=(path/'stream.jsonl').read_text().splitlines();rows=[];truncated=False
    for i,l in enumerate(lines):
        try:rows.append(json.loads(l))
        except json.JSONDecodeError:
            if i!=len(lines)-1:raise
            truncated=True
    assert len(rows)>=2
    return spec,rows,truncated
def summarise(spec,rows,stride):
    nu=float(Fraction(spec['nu']))
    assert rows[-1]['t']<=spec['T']+1e-10
    seq=[S18.budget(x,nu) for x in rows]
    common=seq[::stride]
    stats,trace=C19.analyze(common)
    total=S18.window(common);dense=S18.window(seq)
    stats.update(window=total,native_window=dense,native_samples=len(rows),common_samples=len(common),native_T=rows[-1]['t'],completed=abs(rows[-1]['t']-spec['T'])<1e-10,planned_T=spec['T'],
      peak_G=peak(common,'Ggeo'),peak_B=peak(rows[::stride],'P'),peak_D=peak(rows[::stride],'D'),peak_Z=peak(rows[::stride],'Z'),
      peak_palinstrophy=peak(common,'Ppal'),peak_omega=peak(rows[::stride],'omega_max'),
      max_projection_or_residual=max(abs(x['residual']) for x in common),
      near_spatial='NOT MEASURED; no full field series or compatible near/far channel in native CAPTURE',
      status='SAMPLED GALERKIN, NO SPATIAL OR CONTINUUM CERTIFICATE')
    def jplus(rs):
        return math.fsum((b['t']-a['t'])*sum(w*max(0,f+(g-f)*x)**2*(a['Z']+(b['Z']-a['Z'])*x) for w,x in ((1,l),(4,(l+h)/2),(1,h)))*(h-l)/6
                  for a,b in zip(rs,rs[1:]) for f,g in ((2*a['H'],2*b['H']),) if max(f,g)>0
                  for l,h in ((-f/(g-f) if f<0 else 0., -f/(g-f) if g<0 else 1.),))
    stats['Jplus_common']=jplus(rows[::stride]);stats['Jplus_native']=jplus(rows)
    def clock_at(t):
        import bisect
        tt=[r['t'] for r in rows];i=bisect.bisect_left(tt,t)
        if i==0:return rows[0]['tau']
        p,q=rows[i-1:i+1]
        return p['tau']+(t-p['t'])*(q['tau']-p['tau'])/(q['t']-p['t'])
    for e in stats['episodes']:e['energy_clock_duration']=clock_at(e['t1'])-clock_at(e['t0'])
    stats['reactivations_sampled']=max(0,len(stats['episodes'])-1)
    return stats,trace
def peak(rows,k):
    x=max(rows,key=lambda a:a[k])
    return dict(t=x['t'],value=x[k],left_boundary=x is rows[0],right_boundary=x is rows[-1])
def prefix(ref,rs,stride):
    rows=rs[::stride];p=[r for r in rows if r['t']<=ref[-1]['t']+1e-12]
    base=ref[:len(p)]
    assert len(p)>1 and max(abs(x['t']-y['t']) for x,y in zip(base,p))<1e-12
    keys=('Z','E','P','D','H','G','tail_enstrophy','Pdot','Ddot')
    return dict(samples=len(p),last_matched_t=p[-1]['t'],max_relative={k:max(abs(x[k]-y[k])/(1+abs(x[k])) for x,y in zip(base,p)) for k in keys},
                initial_match=max(abs(base[0][k]-p[0][k])/(1+abs(base[0][k])) for k in keys))
def main():
    arg=argparse.ArgumentParser()
    arg.add_argument('--dns',type=Path);arg.add_argument('--out',type=Path,required=True)
    arg.add_argument('--reference',type=Path);arg.add_argument('--archive',action='append',default=[])
    arg.add_argument('--stride',type=int,default=1);a=arg.parse_args()
    o={};a.out.mkdir(parents=True,exist_ok=True)
    for entry in a.archive:
        tag,file=entry.split('=',1);spec,rows=archive(Path(file),tag);o[tag],_=summarise(spec,rows,1)
    if a.dns:
        spec,rows,broken=stream(a.dns);o['trajectory'],trace=summarise(spec,rows,a.stride);o['trajectory']['terminal_json_truncated']=broken
        if a.reference:
            ref_spec,ref=archive(a.reference,'tg64')
            assert all(spec[k]==ref_spec[k] for k in ('n','case','nu','amplitude'))
            o['old_prefix']=prefix(ref,rows,a.stride)
            assert o['old_prefix']['initial_match']<1e-9
            if a.stride==1:
                assert max(o['old_prefix']['max_relative'].values())<1e-7
        with (a.out/'transient-ledger.csv').open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=trace[0]);w.writeheader();w.writerows(trace)
    (a.out/'transient-summary.json').write_text(json.dumps(o,indent=2,allow_nan=False))
    for k,v in o.items():
        print('TRANSIENT20',k,json.dumps({x:v[x] for x in ('peak_G','peak_B','peak_D','Jplus_common','completed','reactivations_sampled') if x in v} or v),flush=True)
if __name__=='__main__':main()
