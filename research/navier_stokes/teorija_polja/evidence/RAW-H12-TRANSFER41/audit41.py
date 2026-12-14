"""Integrity, trace signs, common enclosures and numerical comparison for both actions."""
import hashlib,sys,csv,json,zipfile
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict,Counter
here=Path(__file__).resolve().parent
prior=here.parent/'RAW-H12-DISSIPATION40'
def validate(folder=None):
    records={};summary={};boxes=defaultdict(list);count=0
    if (here/'archives.json').exists():records={r['file']:r for r in json.loads((here/'archives.json').read_text())}
    outputs={}
    for lab in ('r16','r24'):
        for campaign in (41,42):
            file=lab+('-self' if campaign==42 else '')+'.json.out'
            if folder:
                r=records[file];path=folder/('ci'+str(campaign))/(r['name']+'.zip')
                assert hashlib.sha256(path.read_bytes()).hexdigest()==r['archive_sha256']
                with zipfile.ZipFile(path) as a:
                    assert a.testzip() is None and a.namelist()==[file]
                    raw=a.read(file)
                if (here/file).exists():assert raw==(here/file).read_bytes()
            else:raw=(here/file).read_bytes()
            if records:assert hashlib.sha256(raw).hexdigest()==records[file]['json_sha256']
            d=json.loads(raw);outputs[campaign,lab]=d
            assert d['case']['seed']==417150 and F(d['h'])==F(25,576)
            s=set(map(tuple,d['support']))
            assert len(s)==1920 and all(tuple(-x for x in k) in s for k in s)
            if campaign==42:
                old=outputs[41,lab]
                assert old['support']==d['support']
                for tag in ('cells','rates'):assert old[tag]==d[tag][:len(old[tag])]
            for mode,path in d['paths'].items():
                a=b=F(0);neg=0
                t=path['trace']
                for i,z in enumerate(t):
                    assert max(a,F(z['a']))==F(z['A'])
                    assert max(b,F(z['b']))==F(z['B'])<F(z['R'])
                    a,b=F(z['a']),F(z['b'])
                    if campaign==42 and z['method']=='tangent':
                        assert 3*F(d['constants'][str(z['tau'])])*F(z['R'])<=4*F(1,200)*F(z['y'])
                    if i==neg and F(z['hi'])<0:neg+=1
                count+=len(t)
                assert [len(t)//16+1,len(t)%16+1]==path['failed']
                assert neg==path['negative'] and F(path['through'])==F(len(t),16)
                assert F(path['negative_time'])==F(25*neg,9216) and F(path['time'])==F(25*len(t),9216)
                phys=path['physical'];rows=phys['rows']
                assert len(rows)==len(t)//16
                simultaneous=0
                for i,u in enumerate(rows,1):
                    assert u['step']==i and F(u['time'])==F(25*i,576)
                    for key in ('E','Z','rho','P_integral'):
                        lo,hi=map(F,u[key]);assert lo<=hi
                        boxes[i,key].append((lo,hi))
                    if F(u['P_integral'][0])>0 and F(u['Z'][1])<F(phys['Z0']) and F(u['rho'][1])<F(phys['rho0']):simultaneous+=1
                summary[f'{campaign}-{lab}-{mode}']=dict(through=len(t)/16,negative=neg/16,time=path['time'],negative_time=path['negative_time'],
                    failed=path['failed'],b24=t[383]['b'],b28=t[447]['b'],joint=simultaneous,end=rows[-1],
                    largest_negative=max((z['hi'] for z in t[:neg]),key=F),
                    first_unresolved=t[neg]['hi'] if neg<len(t) else None,
                    tau_counts=dict(Counter(z.get('tau',0) for z in t)))
    old=outputs[41,'r16']['paths']['gram']
    if (prior/'weight1920.json').exists():
        before=json.loads((prior/'weight1920.json').read_text())['paths']['both16']
        assert all(v==before[k] for k,v in old.items())
    shared=len(set(map(tuple,outputs[41,'r16']['support']))&set(map(tuple,outputs[41,'r24']['support'])))//2
    assert shared==935
    ranges={};multi=0
    for (i,key),vals in sorted(boxes.items()):
        lo=max(x for x,y in vals);hi=min(y for x,y in vals)
        assert lo<=hi
        if len(vals)>1:multi+=1
        ranges.setdefault(i,{})[key]=[str(lo),str(hi)]
    diagnostics={}
    for grid in (80,96):
        rows=list(csv.DictReader((prior/f'dns-{grid}-256.csv').open()))
        assert len(rows)==257
        missed=[]
        for i,bounds in ranges.items():
            for k in ('E','Z','rho'):
                v=F(rows[2*i][k]);lo,hi=map(F,bounds[k])
                if not lo<=v<=hi:missed.append([i,k])
        diagnostics[grid]=dict(tests=3*len(ranges),outside=missed)
    r0=F(summary['41-r16-gram']['b24']);r1=F(summary['42-r24-phase']['b24'])
    result=dict(shared_pairs=shared,accepted_parts=count,common_intervals=multi,b24_reduction=float(1-r1/r0),
                results=summary,intersections=ranges,DNS_comparisons=diagnostics)
    print(shared,count,multi,result['b24_reduction'],diagnostics)
    (here/'results.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')

if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    validate(Path(sys.argv[1]) if len(sys.argv)>1 else None)
