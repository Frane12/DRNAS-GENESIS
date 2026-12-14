"""Use the 16-part LAP44 error caps for physical endpoints, independently of the sign refinement."""
from audit43 import *
def check(stream):
    d=load_original('deep')
    raw=(ROOT43/'deep-lap.json.out').read_bytes()
    earlier=json.loads((ROOT43/'results.json').read_text())
    assert sha(raw)==earlier['results']['deep']['lap44']['sha256']
    o=json.loads(raw)
    ts=trace(o,True)
    geom_rows=[];tt=[];stats=[];orig=[];orig_tt=[];v=field
    for j,p in enumerate(stream):
        assert p[0]==v
        z=lift(d['cells'][j])
        end={}
        for w in p:prev.addraw(end,w)
        v={k:x for k,x in end.items() if any(x)}
        prev.field_check(v)
        assert tuple(geom(p))==(z['g'],z['H'],z['m'])
        stats.append((poly_stats(p),end_stats(v)))
        for src,info,caps in ((ts,geom_rows,tt),(d['paths']['phase']['trace'],orig,orig_tt)):
            piece=src[j*16:j*16+16]
            if len(piece)<16:continue
            u=dict(g=z['g'],H=z['H'],A=max(F(x['A']) for x in piece),a_end=F(piece[-1]['a']))
            info.append(dict(z,dt=h,geometry=dict(gram=u)))
            caps.append(dict(end=F(piece[-1]['b']),peak=max(F(x['B']) for x in piece)))
    def compute(cells,caps):
        return physical(dict(case=case,cells=cells,routes=dict(combined=dict(trace=caps))),stats)
    assert len(tt)==43 and len(orig_tt)==42
    assert norm(compute(orig,orig_tt))==d['paths']['phase']['physical']
    out=compute(geom_rows,tt);joint=0
    for i,r in enumerate(out['rows'],1):
        assert r['step']==i and r['time']==i*h
        joint+=int(r['P_integral'][0]>0 and r['Z'][1]<out['Z0'] and r['rho'][1]<out['rho0'])
        if i<=42:
            for k,bracket in earlier['intersections'][str(i)].items():
                lo,hi=map(F,bracket)
                assert max(lo,r[k][0])<=min(hi,r[k][1])
    tests={}
    for grid in (80,96):
        file=ROOT43.parent/'RAW-H12-DISSIPATION40'/f'dns-{grid}-256.csv'
        with file.open() as f:rows=list(csv.DictReader(f))
        missed=[]
        for i,r in enumerate(out['rows'],1):
            assert abs(F(rows[2*i]['t'])-i*h)<F(1,10**12)
            for k in ('E','Z','rho'):
                if not r[k][0]<=F(rows[2*i][k])<=r[k][1]:missed.append((i,k))
        tests[grid]=dict(tests=len(tt)*3,outside=missed,
                         end={k:rows[86][k] for k in ('E','Z','rho','P','nuJ','Zdot')})
    print('JOINT',joint,tests)
    print({k:list(map(float,r[k])) for k in ('E','Z','rho','P_integral')})
    result=dict(joint=joint,parts_per_cell=16,DNS=tests,**out)
    (ROOT43/'balance.json').write_text(json.dumps(result,default=str,indent=2,sort_keys=True)+'\n')

if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    check(rebuild('deep',43))
