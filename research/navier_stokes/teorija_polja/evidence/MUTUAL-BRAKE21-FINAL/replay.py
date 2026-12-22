"""MUTUAL-BRAKE21 final independent replay: no new DNS."""
import argparse, csv, hashlib, io, json, math, sys, zipfile
from pathlib import Path
from fractions import Fraction
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'SELF-BRAKE18'))
from replay import budget,window
def load(raw,m):
    assert hashlib.sha256(raw).hexdigest()==m['sha256']
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert z.testzip() is None
        def read(s):
            x=[n for n in z.namelist() if n.endswith(s)]
            assert len(x)==1
            return z.read(x[0])
        spec=json.loads(read('/spec.json'))
        nu=float(Fraction(spec['nu']))
        rows=[budget(json.loads(x),nu) for x in read('/stream.jsonl').splitlines()]
        return rows,spec
def joint(rows,keys):
    episodes=[]
    channels=('Gprime','NL','viscous','residual','Z')
    for a,b in zip(rows,rows[1:]):
        h=b['t']-a['t'];assert h>0
        lo,hi=0.,1.
        for k in keys:
            p,q=a[k],b[k]
            if max(p,q)<=0: hi=-1.;break
            if p<0: lo=max(lo,-p/(q-p))
            if q<0: hi=min(hi,-p/(q-p))
        if hi<=lo: continue
        def v(k,x):return a[k]+x*(b[k]-a[k])
        u0,u1=v('t',lo),v('t',hi)
        doses={k:h*(hi-lo)*(v(k,lo)+v(k,hi))/2 for k in channels}
        if episodes and abs(episodes[-1]['t1']-u0)<1e-12:
            ep=episodes[-1]
            for k,value in doses.items():ep[k]+=value
            ep['t1']=u1
        else:episodes.append(dict(t0=u0,t1=u1,**doses))
    for e in episodes:
        e['duration']=e['t1']-e['t0']
        e['left_censored']=abs(e['t0']-rows[0]['t'])<1e-12
        e['right_censored']=abs(e['t1']-rows[-1]['t'])<1e-12
        assert math.isclose(e['Gprime'],e['NL']+e['viscous']+e['residual'],abs_tol=1e-12,rel_tol=1e-9)
    return episodes
def summarize(rows):
    facts=window(rows)
    gpeak=max(rows,key=lambda a:a['Ggeo']); gp_peak=max(rows,key=lambda a:a['Gprime'])
    return dict(first_time=rows[0]['t'],n=len(rows),T=rows[-1]['t'],F_positive_sample_count=sum(x['H']>0 for x in rows),
       max_H=max(x['H'] for x in rows),G_peak={k:gpeak[k] for k in ('t','Ggeo','Gprime','NL','viscous','residual','H')},
       Gprime_peak={k:gp_peak[k] for k in ('t','Ggeo','Gprime')},
       G_initial=rows[0]['Ggeo'],G_final=rows[-1]['Ggeo'],
       integral_abs_residual=2*math.fsum(c['residual'] for c in joint(rows,('residual',)))-math.fsum(c['residual'] for c in joint(rows,())),
       integrated_Gprime=facts['unmasked_integral_Gprime'],
       G_integral_endpoint_defect=facts['unmasked_integral_Gprime']-facts['delta_G'],
       total_positive_G_variation=facts['unmasked_total_variation_positive'],
       max_tail=facts['max_tail'],
       drive=joint(rows,('NL','viscous')),active_drive=joint(rows,('NL','viscous','H')),
       growth=joint(rows,('Gprime',)))
def combined(data,meta):
    parsed={k:load(data[k],m) for k,m in meta.items()}
    keys=list(parsed);t=[a['t'] for a in parsed[keys[0]][0]]
    out={}
    for k,(rows,spec) in parsed.items():
        stride=meta[k]['stride'];assert (len(rows)-1)%stride==0
        common=rows[::stride]
        assert len(t)==len(common)
        assert max(abs(p-q['t']) for p,q in zip(t,common))<1e-11
        out[k]=dict(source=meta[k],spec=spec,native=summarize(rows),common=summarize(common))
    return out
def main():
    q=argparse.ArgumentParser();q.add_argument('--manifest',type=Path,required=True);q.add_argument('--zip',action='append',required=True)
    a=q.parse_args();m=json.loads(a.manifest.read_text())
    data={k:Path(f).read_bytes() for k,f in (s.split('=',1) for s in a.zip)}
    assert data.keys()==m.keys()
    print(json.dumps(combined(data,m),indent=2,allow_nan=False))
if __name__=='__main__':main()
